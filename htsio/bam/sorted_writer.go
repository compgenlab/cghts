package bam

import (
	"bufio"
	"cmp"
	"fmt"
	"io"
	"path/filepath"
	"strconv"
	"strings"
	"sync"

	"github.com/compgenlab/cghts/htsio"
	"github.com/compgenlab/cghts/support/extsort"
)

const (
	defaultMaxMemory = 768 * 1024 * 1024
)

// sortedWriter collects SamRecords and writes them sorted to a BAM file, by
// coordinate or by name, in the same order as samtools sort (coordinate) or
// samtools sort -N (name, byte order). Records that do not fit in memory are
// sorted through extsort: spilled as compressed SAM-text runs and merged.
//
// Ties keep input order, so the output is a function of the input alone. The
// sort used to be unstable, and equal records came out in either order.
type sortedWriter struct {
	filename  string
	outWriter io.Writer // non-nil for FromWriter variant
	header    *htsio.SamHeader
	refIdx    map[string]int32
	sortCoord bool
	threads   int // BGZF compression threads (0 or 1 = single-threaded)

	tmpDir string
	maxMem int

	sorter  *extsort.Sorter[*sortRec]
	arrived int64

	mu     sync.Mutex
	closed bool
	err    error
}

// sortRec is a record with what the order needs besides the record: its
// input position, for ties, and its reference index from the header.
type sortRec struct {
	rec     *htsio.SamRecord
	arrival int64
	tid     int32 // -1 for unmapped (RNAME *) or a reference not in the header
}

// NewSortedWriter creates a sorted BAM writer. If sortCoord is true, records
// are coordinate-sorted; otherwise name-sorted. tmpPrefix, if given, says
// where temporary files go (its directory is used); by default they go
// beside the output file.
func NewSortedWriter(filename string, header *htsio.SamHeader, sortCoord bool, tmpPrefix ...string) (*sortedWriter, error) {
	prefix := ""
	if len(tmpPrefix) > 0 {
		prefix = tmpPrefix[0]
	}
	return newSortedWriter(filename, nil, header, sortCoord, prefix)
}

// NewSortedWriterFromWriter creates a sorted BAM writer that writes the final
// output to w. tmpPrefix is optional; if empty, temporary files go to the
// system temp directory.
func NewSortedWriterFromWriter(w io.Writer, header *htsio.SamHeader, sortCoord bool, tmpPrefix ...string) (*sortedWriter, error) {
	prefix := ""
	if len(tmpPrefix) > 0 {
		prefix = tmpPrefix[0]
	}
	return newSortedWriter("", w, header, sortCoord, prefix)
}

func newSortedWriter(filename string, w io.Writer, header *htsio.SamHeader, sortCoord bool, tmpPrefix string) (*sortedWriter, error) {
	sw := &sortedWriter{
		filename:  filename,
		outWriter: w,
		header:    header,
		sortCoord: sortCoord,
		maxMem:    defaultMaxMemory,
		refIdx:    make(map[string]int32),
	}
	switch {
	case tmpPrefix != "":
		sw.tmpDir = filepath.Dir(tmpPrefix)
	case filename != "":
		// Beside the output: the same filesystem, which has room for it.
		sw.tmpDir = filepath.Dir(filename)
	}
	if header != nil {
		for i, hr := range header.References() {
			sw.refIdx[hr.Name] = int32(i)
		}
	}
	return sw, nil
}

func (sw *sortedWriter) Write(rec *htsio.SamRecord) error {
	sw.mu.Lock()
	defer sw.mu.Unlock()

	if sw.closed {
		return fmt.Errorf("bam: writer is closed")
	}
	if sw.err != nil {
		return sw.err
	}
	if sw.sorter == nil {
		compare := sw.compareCoord
		if !sw.sortCoord {
			compare = compareName
		}
		sw.sorter = extsort.New(compare, sw.codec(), sw.maxMem, sw.tmpDir)
	}
	sw.arrived++
	if err := sw.sorter.Add(&sortRec{rec: rec, arrival: sw.arrived, tid: sw.refID(rec)}); err != nil {
		sw.err = err
		return err
	}
	return nil
}

func (sw *sortedWriter) Close() error {
	sw.mu.Lock()
	defer sw.mu.Unlock()

	if sw.closed {
		return nil
	}
	sw.closed = true
	if sw.sorter != nil {
		defer sw.sorter.Remove()
	}
	if sw.err != nil {
		return sw.err
	}

	w, err := sw.openOutput()
	if err != nil {
		return err
	}
	if sw.sorter != nil {
		err = sw.sorter.Each(func(r *sortRec) error { return w.Write(r.rec) })
	}
	if cerr := w.Close(); err == nil {
		err = cerr
	}
	return err
}

// compareCoord is samtools sort's coordinate order: reference in header
// order, unmapped (no reference) last; then position; then forward strand
// before reverse; then input order.
func (sw *sortedWriter) compareCoord(a, b *sortRec) int {
	if a.tid != b.tid {
		switch {
		case a.tid == -1:
			return 1
		case b.tid == -1:
			return -1
		}
		return cmp.Compare(a.tid, b.tid)
	}
	if c := cmp.Compare(a.rec.Pos, b.rec.Pos); c != 0 {
		return c
	}
	if c := cmp.Compare(a.rec.Flag&0x10, b.rec.Flag&0x10); c != 0 {
		return c
	}
	return cmp.Compare(a.arrival, b.arrival)
}

// compareName is samtools sort -N's order: read name in byte order; then
// first mate before second (flags 0x40/0x80); then input order.
func compareName(a, b *sortRec) int {
	if c := strings.Compare(a.rec.ReadName, b.rec.ReadName); c != 0 {
		return c
	}
	if c := cmp.Compare(a.rec.Flag&0xC0, b.rec.Flag&0xC0); c != 0 {
		return c
	}
	return cmp.Compare(a.arrival, b.arrival)
}

func (sw *sortedWriter) refID(rec *htsio.SamRecord) int32 {
	if rec.RefName == "*" {
		return -1
	}
	if id, ok := sw.refIdx[rec.RefName]; ok {
		return id
	}
	return -1
}

// codec stores a record in a sort run as its input position, a tab, and the
// record as a SAM line. SAM text is lossless for a SamRecord, which already
// holds tags in their SAM form (the BAM writer chooses integer widths again
// either way). Only tags in TagOrder are written, as the BAM writer does.
func (sw *sortedWriter) codec() extsort.Codec[*sortRec] {
	return extsort.Codec[*sortRec]{
		Encode: func(w *bufio.Writer, r *sortRec) {
			rec := r.rec
			w.WriteString(strconv.FormatInt(r.arrival, 10))
			for _, f := range []string{rec.ReadName, strconv.Itoa(rec.Flag), rec.RefName, strconv.Itoa(rec.Pos),
				strconv.Itoa(rec.MapQ), rec.Cigar, rec.RefNext, strconv.Itoa(rec.PosNext),
				strconv.Itoa(rec.InsertLen), rec.Seq, rec.Qual} {
				w.WriteByte('\t')
				w.WriteString(f)
			}
			for _, tag := range rec.TagOrder {
				if t, ok := rec.Tags[tag]; ok {
					w.WriteByte('\t')
					w.WriteString(tag)
					w.WriteByte(':')
					w.WriteByte(t.Type)
					w.WriteByte(':')
					w.WriteString(t.Value)
				}
			}
		},
		Decode: func(line string) (*sortRec, error) {
			a, samLine, ok := strings.Cut(line, "\t")
			arrival, err := strconv.ParseInt(a, 10, 64)
			if !ok || err != nil {
				return nil, fmt.Errorf("malformed sort run line")
			}
			rec, err := htsio.ParseSamLine(samLine)
			if err != nil {
				return nil, err
			}
			return &sortRec{rec: rec, arrival: arrival, tid: sw.refID(rec)}, nil
		},
		Size: func(r *sortRec) int { return estimateRecordSize(r.rec) },
	}
}

// SetThreads sets the number of BGZF compression threads for output writing.
// Must be called before any writes. If threads <= 1, compression is single-threaded.
func (sw *sortedWriter) SetThreads(n int) {
	sw.threads = n
}

// openOutput creates a BAM writer for the final sorted output.
func (sw *sortedWriter) openOutput() (*Writer, error) {
	if sw.outWriter != nil {
		return NewWriterFromWriterWithThreads(sw.outWriter, sw.header, sw.threads), nil
	}
	return NewWriterWithThreads(sw.filename, sw.header, sw.threads)
}

func estimateRecordSize(rec *htsio.SamRecord) int {
	size := 200
	size += len(rec.ReadName)
	size += len(rec.Cigar)
	size += len(rec.Seq)
	size += len(rec.Qual)
	size += len(rec.RefName)
	size += len(rec.RefNext)
	for k, v := range rec.Tags {
		size += len(k) + len(v.Value) + 16
	}
	return size
}
