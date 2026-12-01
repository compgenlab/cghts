package cram

import (
	"bytes"
	"context"
	"fmt"
	"io"
	"iter"
	"os"
	"strings"

	"github.com/compgenlab/cghts/htsio"
	"github.com/compgenlab/cghts/iosource"
	"github.com/compgenlab/cghts/seqio"
)

func init() {
	htsio.RegisterReader(htsio.ReaderRegistration{
		Detect: func(magic []byte) bool {
			return bytes.HasPrefix(magic, []byte("CRAM"))
		},
		NewFromFile: func(filename string, opts *htsio.SamReaderOpts) (htsio.SamReader, error) {
			if opts == nil {
				opts = htsio.NewSamReaderOpts()
			}
			return NewReader(filename, opts.RefPathValue(), opts)
		},
		NewFromSource: func(src iosource.ByteSource, locator string, opts *htsio.SamReaderOpts) (htsio.SamReader, error) {
			if opts == nil {
				opts = htsio.NewSamReaderOpts()
			}
			return NewReaderFromSource(src, locator, opts.RefPathValue(), opts)
		},
		NewFromStream: func(r io.ReadCloser, opts *htsio.SamReaderOpts) (htsio.SamReader, error) {
			if opts == nil {
				opts = htsio.NewSamReaderOpts()
			}
			return NewReaderFromStream(r, "", opts.RefPathValue(), opts)
		},
	})
}

// Reader reads CRAM files and implements htsio.SamReader.
type Reader struct {
	r        io.Reader
	src      io.ReadCloser
	filename string
	fileDef  *fileDefinition
	hdr      *htsio.SamHeader
	refs     []refInfo
	refMap   map[string]int // ref name → index
	ref      seqio.ReferenceReader
	opts     *htsio.SamReaderOpts
	idx      *craiIndex // lazily loaded CRAI index for Query
	// queryRS is a second seekable view used by Query, independent of the
	// sequential reader's position. It is an *os.File for a local CRAM and a
	// section over a ByteSource for a remote one.
	queryRS io.ReadSeeker
	queryC  io.Closer
	source  iosource.ByteSource
	locator string
}

// NewReader creates a CRAM reader from a file path.
// refPath is the path to the reference FASTA. If empty, the reader
// will attempt to find the reference from the UR field in @SQ header lines.
// opts may be nil for default options.
func NewReader(filename string, refPath string, opts ...*htsio.SamReaderOpts) (*Reader, error) {
	f, err := os.Open(filename)
	if err != nil {
		return nil, err
	}
	var o *htsio.SamReaderOpts
	if len(opts) > 0 {
		o = opts[0]
	}
	return NewReaderFromStream(f, filename, refPath, o)
}

// NewReaderFromStream creates a CRAM reader from an io.ReadCloser.
// The stream must be positioned at the start of a CRAM file (possibly
// with peeked bytes prepended). filename is used for index lookups.
// opts may be nil for default options.
func NewReaderFromStream(rc io.ReadCloser, filename string, refPath string, opts *htsio.SamReaderOpts) (*Reader, error) {
	if opts == nil {
		opts = htsio.NewSamReaderOpts()
	}
	cr := &Reader{
		r:        rc,
		src:      rc,
		filename: filename,
		opts:     opts,
	}

	// Read file definition.
	var err error
	cr.fileDef, err = readFileDefinition(cr.r)
	if err != nil {
		rc.Close()
		return nil, fmt.Errorf("cram: %w", err)
	}

	// Read header container.
	if err := cr.readHeaderContainer(); err != nil {
		rc.Close()
		return nil, fmt.Errorf("cram: reading header: %w", err)
	}

	// Set up reference: prefer pre-opened ReferenceReader, then refPath, then header UR,
	// then REF_CACHE/REF_PATH env vars, then refget API.
	if opts.RefReaderValue() != nil {
		cr.ref = opts.RefReaderValue()
	} else {
		if refPath == "" {
			refPath, err = cr.findReferenceFromHeader()
			if err != nil {
				rc.Close()
				return nil, err
			}
		}
		if refPath != "" {
			cr.ref, err = seqio.OpenReference(refPath)
			if err != nil {
				rc.Close()
				return nil, fmt.Errorf("cram: %w", err)
			}
		} else {
			// Try MD5-based reference providers as fallback.
			cr.ref = cr.tryMD5ReferenceProviders()
		}
	}

	return cr, nil
}

// version returns the major version of the CRAM file.
func (cr *Reader) version() byte {
	return cr.fileDef.Major
}

// Header returns the parsed SAM header.
func (cr *Reader) Header() (*htsio.SamHeader, error) {
	return cr.hdr, nil
}

// Close releases resources.
func (cr *Reader) Close() error {
	if cr.ref != nil {
		cr.ref.Close()
	}
	if cr.queryC != nil {
		cr.queryC.Close()
	}
	if cr.src != nil {
		return cr.src.Close()
	}
	return nil
}

// Query returns an iterator over records overlapping the 0-based half-open
// region [start, end) on the given reference. Requires a .crai index file.
func (cr *Reader) Query(ref string, start, end int) (iter.Seq2[*htsio.SamRecord, error], error) {
	if cr.filename == "" && cr.source == nil {
		return nil, fmt.Errorf("cram: Query requires a file- or source-backed reader (a pure stream cannot seek)")
	}

	seqID, ok := cr.refMap[ref]
	if !ok {
		return nil, fmt.Errorf("cram: unknown reference %q", ref)
	}

	// Lazily load the CRAI index, from wherever the data lives.
	if cr.idx == nil {
		var idx *craiIndex
		var err error
		if cr.source != nil {
			rc, ferr := iosource.Sibling(context.Background())(cr.locator, ".crai")
			if ferr != nil {
				return nil, fmt.Errorf("cram: loading CRAI index: %w", ferr)
			}
			idx, err = loadCRAIFrom(rc)
			rc.Close()
		} else {
			idx, err = loadCRAI(cr.filename + ".crai")
		}
		if err != nil {
			return nil, fmt.Errorf("cram: loading CRAI index: %w", err)
		}
		cr.idx = idx
	}

	// Find overlapping slices.
	entries := cr.idx.query(seqID, start, end)
	if len(entries) == 0 {
		return func(yield func(*htsio.SamRecord, error) bool) {}, nil
	}

	// Lazily obtain the seekable view queries need.
	if cr.queryRS == nil {
		if cr.source != nil {
			size, err := cr.source.Size()
			if err != nil {
				return nil, err
			}
			cr.queryRS = io.NewSectionReader(cr.source, 0, size)
		} else {
			f, err := os.Open(cr.filename)
			if err != nil {
				return nil, err
			}
			cr.queryRS, cr.queryC = f, f
		}
	}

	return cr.iterCraiEntries(entries, seqID, start, end), nil
}

// iterCraiEntries returns an iterator that reads records from the CRAI entries,
// filtering to those overlapping [start, end) on seqID.
func (cr *Reader) iterCraiEntries(entries []craiEntry, seqID, start, end int) iter.Seq2[*htsio.SamRecord, error] {
	return func(yield func(*htsio.SamRecord, error) bool) {
		for _, entry := range entries {
			// Seek to the container.
			if _, err := cr.queryRS.Seek(entry.containerOffset, io.SeekStart); err != nil {
				yield(nil, fmt.Errorf("cram: seeking to container: %w", err))
				return
			}

			// Read container header.
			ch, err := readContainerHeader(cr.queryRS, cr.version())
			if err != nil {
				yield(nil, fmt.Errorf("cram: reading container header: %w", err))
				return
			}
			if ch.isEOF() {
				continue
			}

			// Read compression header (first block).
			compHdrBlock, err := readBlock(cr.queryRS, cr.version())
			if err != nil {
				yield(nil, fmt.Errorf("cram: reading compression header: %w", err))
				return
			}
			if compHdrBlock.contentType != blockContentCompressionHeader {
				yield(nil, fmt.Errorf("cram: expected compression header, got type %d", compHdrBlock.contentType))
				return
			}
			compHdr, err := readCompressionHeader(compHdrBlock.data)
			if err != nil {
				yield(nil, fmt.Errorf("cram: parsing compression header: %w", err))
				return
			}

			// Read remaining blocks (slices).
			remainingBlocks := ch.NumBlocks - 1
			for remainingBlocks > 0 {
				sliceHdrBlock, err := readBlock(cr.queryRS, cr.version())
				if err != nil {
					yield(nil, fmt.Errorf("cram: reading slice header: %w", err))
					return
				}
				remainingBlocks--

				if sliceHdrBlock.contentType != blockContentSliceHeader {
					yield(nil, fmt.Errorf("cram: expected slice header, got type %d", sliceHdrBlock.contentType))
					return
				}

				sh, err := readSliceHeader(sliceHdrBlock.data)
				if err != nil {
					yield(nil, fmt.Errorf("cram: parsing slice header: %w", err))
					return
				}

				coreData := []byte{}
				externalBlocks := make(map[int32][]byte)
				for i := int32(0); i < sh.numBlocks; i++ {
					blk, err := readBlock(cr.queryRS, cr.version())
					if err != nil {
						yield(nil, fmt.Errorf("cram: reading slice block %d: %w", i, err))
						return
					}
					remainingBlocks--
					switch blk.contentType {
					case blockContentCoreData:
						coreData = blk.data
					case blockContentExternalData:
						externalBlocks[blk.contentID] = blk.data
					}
				}

				// Load reference.
				var refSeq []byte
				refOffset := 0
				if sh.embeddedRefID >= 0 {
					if embData, ok := externalBlocks[sh.embeddedRefID]; ok {
						refSeq = embData
						refOffset = int(sh.alignmentStart) - 1
					}
				} else if sh.refSeqID >= 0 {
					if cr.ref == nil {
						refName := "?"
						if int(sh.refSeqID) < len(cr.refs) {
							refName = cr.refs[sh.refSeqID].name
						}
						yield(nil, fmt.Errorf("cram: reference sequence %q required but no reference FASTA provided (use --cram-ref)", refName))
						return
					}
					if int(sh.refSeqID) < len(cr.refs) {
						rStart := int(sh.alignmentStart) - 1
						rEnd := rStart + int(sh.alignmentSpan)
						seq, err := cr.ref.GetSequenceRange(cr.refs[sh.refSeqID].name, rStart, rEnd)
						if err != nil {
							yield(nil, fmt.Errorf("cram: %w", err))
							return
						}
						refSeq = seq
						refOffset = rStart
					}
				}

				records, err := decodeSliceRecords(sh, compHdr, coreData, externalBlocks, cr.refs, nil)
				if err != nil {
					yield(nil, fmt.Errorf("cram: decoding slice records: %w", err))
					return
				}

				for i := range records {
					rec := &records[i]
					recRefSeq := refSeq
					recRefOffset := refOffset
					if sh.refSeqID == -2 && cr.ref != nil && rec.refID >= 0 {
						if int(rec.refID) < len(cr.refs) {
							seq, err := cr.ref.GetSequence(cr.refs[rec.refID].name)
							if err == nil {
								recRefSeq = seq
								recRefOffset = 0
							}
						}
					}

					// Filter: record must be on the queried reference and overlap [start, end).
					if int(rec.refID) != seqID {
						continue
					}
					recStart := int(rec.alignPos) - 1 // convert 1-based to 0-based
					recEnd := recordRefEnd(rec)
					if recStart >= end || recEnd <= start {
						continue
					}

					samRec := cr.cramToSam(rec, compHdr, recRefSeq, recRefOffset)
					if !cr.opts.PassesFilters(samRec) {
						continue
					}
					if !yield(samRec, nil) {
						return
					}
				}
			}
		}
	}
}

// Records returns an iterator over all records in the CRAM file.
func (cr *Reader) Records() iter.Seq2[*htsio.SamRecord, error] {
	return func(yield func(*htsio.SamRecord, error) bool) {
		for {
			// Read next container header.
			ch, err := readContainerHeader(cr.r, cr.version())
			if err != nil {
				if err == io.EOF || err == io.ErrUnexpectedEOF {
					return
				}
				yield(nil, fmt.Errorf("cram: reading container: %w", err))
				return
			}

			if ch.isEOF() {
				return
			}

			// Read all blocks in the container.
			if !cr.processContainer(ch, yield) {
				return
			}
		}
	}
}

// processContainer reads and processes a single data container.
// Returns false if yield returned false (caller should stop).
func (cr *Reader) processContainer(ch *containerHeader, yield func(*htsio.SamRecord, error) bool) bool {
	// First block: compression header.
	compHdrBlock, err := readBlock(cr.r, cr.version())
	if err != nil {
		return yield(nil, fmt.Errorf("cram: reading compression header block: %w", err))
	}
	if compHdrBlock.contentType != blockContentCompressionHeader {
		return yield(nil, fmt.Errorf("cram: expected compression header block, got type %d", compHdrBlock.contentType))
	}

	compHdr, err := readCompressionHeader(compHdrBlock.data)
	if err != nil {
		return yield(nil, fmt.Errorf("cram: parsing compression header: %w", err))
	}

	// Remaining blocks are organized into slices.
	// Each slice starts with a slice header block, followed by a core data block,
	// then external data blocks.
	remainingBlocks := ch.NumBlocks - 1 // minus the compression header

	for remainingBlocks > 0 {
		// Slice header block.
		sliceHdrBlock, err := readBlock(cr.r, cr.version())
		if err != nil {
			return yield(nil, fmt.Errorf("cram: reading slice header block: %w", err))
		}
		remainingBlocks--

		if sliceHdrBlock.contentType != blockContentSliceHeader {
			return yield(nil, fmt.Errorf("cram: expected slice header block, got type %d", sliceHdrBlock.contentType))
		}

		sh, err := readSliceHeader(sliceHdrBlock.data)
		if err != nil {
			return yield(nil, fmt.Errorf("cram: parsing slice header: %w", err))
		}

		// Read the core block and external blocks for this slice.
		coreData := []byte{}
		externalBlocks := make(map[int32][]byte)

		for i := int32(0); i < sh.numBlocks; i++ {
			blk, err := readBlock(cr.r, cr.version())
			if err != nil {
				return yield(nil, fmt.Errorf("cram: reading slice block %d: %w", i, err))
			}
			remainingBlocks--

			switch blk.contentType {
			case blockContentCoreData:
				coreData = blk.data
			case blockContentExternalData:
				externalBlocks[blk.contentID] = blk.data
			}
		}

		// Load reference sequence for this slice.
		var refSeq []byte
		refOffset := 0
		if sh.embeddedRefID >= 0 {
			// Embedded reference: the reference bases are stored in an external block.
			if embData, ok := externalBlocks[sh.embeddedRefID]; ok {
				refSeq = embData
				refOffset = int(sh.alignmentStart) - 1
			}
		} else if sh.refSeqID >= 0 {
			if cr.ref == nil {
				refName := "?"
				if int(sh.refSeqID) < len(cr.refs) {
					refName = cr.refs[sh.refSeqID].name
				}
				return yield(nil, fmt.Errorf("cram: reference sequence %q required but no reference FASTA provided (use --cram-ref)", refName))
			}
			refName := ""
			if int(sh.refSeqID) < len(cr.refs) {
				refName = cr.refs[sh.refSeqID].name
			}
			if refName != "" {
				start := int(sh.alignmentStart) - 1
				end := start + int(sh.alignmentSpan)
				refSeq, err = cr.ref.GetSequenceRange(refName, start, end)
				if err != nil {
					return yield(nil, fmt.Errorf("cram: %w", err))
				}
				refOffset = start
			}
		}

		// Decode records.
		records, err := decodeSliceRecords(sh, compHdr, coreData, externalBlocks, cr.refs, nil)
		if err != nil {
			return yield(nil, fmt.Errorf("cram: decoding slice records: %w", err))
		}

		// Convert to SamRecords and yield.
		for i := range records {
			recRefSeq := refSeq
			recRefOffset := refOffset
			// For multi-ref slices, load the correct reference per record.
			if sh.refSeqID == -2 && cr.ref != nil && records[i].refID >= 0 {
				if int(records[i].refID) < len(cr.refs) {
					rn := cr.refs[records[i].refID].name
					recRefSeq, err = cr.ref.GetSequence(rn)
					if err != nil {
						return yield(nil, fmt.Errorf("cram: %w", err))
					}
					recRefOffset = 0
				}
			}
			samRec := cr.cramToSam(&records[i], compHdr, recRefSeq, recRefOffset)
			if !cr.opts.PassesFilters(samRec) {
				continue
			}
			if !yield(samRec, nil) {
				return false
			}
		}
	}

	return true
}

// cramToSam converts a CRAM record to a SamRecord.
// refOffset is the 0-based offset subtracted from reference positions (non-zero for embedded refs).
func (cr *Reader) cramToSam(rec *cramRecord, ch *compressionHeader, refSeq []byte, refOffset int) *htsio.SamRecord {
	// Reference name
	refName := "*"
	if rec.refID >= 0 && int(rec.refID) < len(cr.refs) {
		refName = cr.refs[rec.refID].name
	}

	// Mate reference name
	mateRefName := "*"
	// Detached records carry the mate's reference; linked ones -- every
	// record in an in-slice chain, the last included, which has no CF 0x4 of
	// its own -- have it filled in by resolveAttachedMates.
	if rec.cramFlags&0x2 != 0 || rec.mateLinked {
		if rec.mateRefID >= 0 && int(rec.mateRefID) < len(cr.refs) {
			mateRefName = cr.refs[rec.mateRefID].name
		}
		if rec.mateRefID == rec.refID && rec.refID >= 0 {
			mateRefName = "="
		}
	}

	// Sequence
	seq := reconstructSequence(rec, ch, refSeq, refOffset)

	// CIGAR
	cigar := reconstructCigar(rec)

	// Quality
	qual := reconstructQual(rec)

	// Tags, in the order the tag dictionary lists them, then RG -- where
	// htslib puts it on decode, since RG travels in its own data series.
	tags := make(map[string]htsio.SamTag)
	var tagOrder []string

	// Add other tags from CRAM tag values
	if int(rec.tagDictIdx) < len(ch.tagDictionary) {
		tagCombo := ch.tagDictionary[rec.tagDictIdx]
		for _, tk := range tagCombo {
			key := tagKeyToITF8(tk)
			raw, ok := rec.tagValues[key]
			if !ok {
				continue
			}
			tagName := string(tk.id[:])
			// cF:C is htslib's own marker (bit 1: don't regenerate MD; 2: NM)
			// and its decoder removes it; it is not part of the record. cghts
			// never regenerates MD/NM, so it only has to be dropped.
			if tagName == "cF" && tk.typ == 'C' && len(raw) == 1 {
				continue
			}
			samType, samValue := cramTagToSAM(tk, raw)
			if _, dup := tags[tagName]; !dup {
				tagOrder = append(tagOrder, tagName)
			}
			tags[tagName] = htsio.SamTag{Type: samType, Value: samValue}
		}
	}
	if rec.readGroup >= 0 {
		rgs := cr.hdr.ReadGroups()
		if int(rec.readGroup) < len(rgs) {
			if _, dup := tags["RG"]; !dup {
				tagOrder = append(tagOrder, "RG")
			}
			tags["RG"] = htsio.SamTag{Type: 'Z', Value: rgs[rec.readGroup]}
		}
	}

	// A detached record keeps its mate's strand and mapping in MF (0x1 mate
	// reverse, 0x2 mate unmapped), as htslib reads them, not only in BF.
	flag := int(rec.bamFlags)
	if rec.cramFlags&0x2 != 0 {
		if rec.mateFlags&0x1 != 0 {
			flag |= 0x20
		}
		if rec.mateFlags&0x2 != 0 {
			flag |= 0x8
		}
	}

	return &htsio.SamRecord{
		ReadName:  rec.readName,
		Flag:      flag,
		RefName:   refName,
		Pos:       int(rec.alignPos),
		MapQ:      int(rec.mapQ),
		Cigar:     cigar,
		RefNext:   mateRefName,
		PosNext:   int(rec.matePos),
		InsertLen: int(rec.templateSize),
		Seq:       seq,
		Qual:      qual,
		Tags:      tags,
		TagOrder:  tagOrder,
	}
}

// readHeaderContainer reads the first (header) container from the CRAM file.
func (cr *Reader) readHeaderContainer() error {
	ch, err := readContainerHeader(cr.r, cr.version())
	if err != nil {
		return fmt.Errorf("reading header container: %w", err)
	}

	// The header container should have one block containing the SAM header text.
	blk, err := readBlock(cr.r, cr.version())
	if err != nil {
		return fmt.Errorf("reading header block: %w", err)
	}

	cr.hdr = htsio.NewSamHeader()

	// The FILE_HEADER block contains an int32 length prefix followed by the SAM text.
	headerData := blk.data
	if len(headerData) >= 4 {
		headerLen := int(headerData[0]) | int(headerData[1])<<8 | int(headerData[2])<<16 | int(headerData[3])<<24
		if headerLen > 0 && headerLen+4 <= len(headerData) {
			headerData = headerData[4 : 4+headerLen]
		} else {
			headerData = headerData[4:]
		}
	}

	headerText := string(headerData)
	for _, line := range strings.Split(headerText, "\n") {
		line = strings.TrimRight(line, "\r")
		if line != "" {
			cr.hdr.AddLine(line)
		}
	}

	// Build refs from header @SQ lines.
	headerRefs := cr.hdr.References()
	cr.refs = make([]refInfo, len(headerRefs))
	cr.refMap = make(map[string]int, len(headerRefs))
	for i, hr := range headerRefs {
		cr.refs[i] = refInfo{name: hr.Name, length: hr.Length}
		cr.refMap[hr.Name] = i
	}

	// Skip remaining blocks in header container if any.
	for i := int32(1); i < ch.NumBlocks; i++ {
		if _, err := readBlock(cr.r, cr.version()); err != nil {
			return fmt.Errorf("skipping header block %d: %w", i, err)
		}
	}

	return nil
}

// tryMD5ReferenceProviders attempts to create a reference reader from MD5-based
// providers (REF_CACHE/REF_PATH env vars, then refget API). Returns nil if
// no M5 tags are found in the header or if no provider can be created.
func (cr *Reader) tryMD5ReferenceProviders() seqio.ReferenceReader {
	md5s := cr.hdr.ReferenceMD5s()
	if len(md5s) == 0 {
		return nil
	}

	// Build lengths and names from header.
	refs := cr.hdr.References()
	lengths := make(map[string]int, len(refs))
	names := make([]string, 0, len(refs))
	for _, ref := range refs {
		lengths[ref.Name] = ref.Length
		names = append(names, ref.Name)
	}

	// Try REF_CACHE/REF_PATH first.
	if r, err := seqio.NewRefCacheReader(md5s, lengths, names); err == nil {
		return r
	}

	// Try refget API.
	if r, err := seqio.NewRefgetReader(md5s, lengths, names); err == nil {
		return r
	}

	return nil
}

// findReferenceFromHeader looks for a UR field in the first @SQ line
// and returns it if it looks like a local file path. Returns an error
// if a UR field is found but the file does not exist.
func (cr *Reader) findReferenceFromHeader() (string, error) {
	for _, line := range cr.hdr.Lines {
		if !strings.HasPrefix(line, "@SQ\t") {
			continue
		}
		for _, field := range strings.Split(line, "\t")[1:] {
			if strings.HasPrefix(field, "UR:") {
				uri := field[3:]
				// Only use local file paths, not URLs.
				if strings.HasPrefix(uri, "/") || strings.HasPrefix(uri, "file://") {
					path := strings.TrimPrefix(uri, "file://")
					if _, err := os.Stat(path); err == nil {
						return path, nil
					}
					return "", fmt.Errorf("cram: reference FASTA from header UR field not found: %s (use --cram-ref to specify)", path)
				}
			}
		}
		break // only check first @SQ
	}
	return "", nil
}

// NewReaderFromSource opens a CRAM from any random-access source, so a remote
// CRAM can be queried by region without being downloaded.
//
// The reference is independent of where the CRAM lives: refLocator may be a
// local path or a remote locator, and a pre-opened reference set on opts takes
// priority over both. All four combinations are valid.
//
// Ownership of src transfers: Close releases it.
func NewReaderFromSource(src iosource.ByteSource, locator, refLocator string, opts *htsio.SamReaderOpts) (*Reader, error) {
	size, err := src.Size()
	if err != nil {
		return nil, err
	}
	rc := io.NopCloser(io.NewSectionReader(src, 0, size))
	cr, err := NewReaderFromStream(rc, locator, refLocator, opts)
	if err != nil {
		src.Close()
		return nil, err
	}
	// NewReaderFromStream records the locator as the filename for messages; the
	// source is what actually backs seeks and sidecar resolution.
	cr.filename = ""
	cr.source, cr.locator = src, locator
	return cr, nil
}

// recordRefEnd is a record's 0-based, exclusive end on the reference: where
// its alignment ends, not its start plus the read length, which a splice or
// deletion makes too short (a 50M60000N50M read missed every query inside its
// intron) and clips or insertions make too long. A record that covers no
// reference -- unmapped beside its mate -- covers one base, as htslib's
// bam_endpos says.
func recordRefEnd(rec *cramRecord) int {
	start := int(rec.alignPos) - 1
	end := start
	if rec.bamFlags&0x4 == 0 {
		end = htsio.CigarAlignEnd(int(rec.alignPos), reconstructCigar(rec))
	}
	if end <= start {
		end = start + 1
	}
	return end
}
