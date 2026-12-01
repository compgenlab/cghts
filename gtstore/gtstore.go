package gtstore

import (
	"compress/gzip"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"slices"
	"sort"
	"strings"
	"sync"
	"time"

	"github.com/compgenlab/cghts/iosource"
)

// A VARSTORE is a collection of VOLUMES read as one.
//
// The three words this package uses, since two of them used to be one word:
//
//	gtstore   the whole archive -- what a caller holds, names and queries
//	volume     one chromosome's worth of it, a complete store on its own
//	shard      a coordinate range within a volume, x3 tables
//
// Volume and shard split by COORDINATE. The three parquet tables -- calls,
// sites, regions -- split by DATA KIND, which is a different axis: every shard
// has all three. They are tables, not a rung on the ladder.
//
// WHY THE ARCHIVE EXISTS. A callset almost never arrives as a single file:
// whole-genome data ships one VCF per chromosome, and converting it gives one
// volume per chromosome. Twenty-five volumes is the wrong unit to manage, to
// register, to grant access to, or to reason about -- a person has one genome,
// and the system should let somebody hold one object that means it.
//
// AND IT IS WHAT MAKES SMALL SHARDS AFFORDABLE, which is the less obvious half.
// A shard index lives in a manifest read on every open, so its size is a budget:
//
//	chr22 at 500 sites a shard    2,000 shards x3 tables    ~100 KB gzipped
//	whole genome at 500            52,000 shards x3         ~2.6 MB gzipped
//
// A single undivided archive therefore forces a choice between coarse shards
// and an unreadable manifest -- and coarse shards are exactly what makes a locus
// query slow. Split by chromosome, each index covers one chromosome and a query
// opens only the chromosomes it touches, so the choice disappears.
//
// THE VOLUMES ARE DISJOINT BY CHROMOSOME. That is what separates an archive
// from the composite PARTS a caller may build above it: parts overlap and need
// a conflict policy, because they are independent observations of the same
// people. Volumes observe different regions of the genome, so a locus is
// answered by exactly one of them and there is nothing to resolve. Modelling
// per-chromosome volumes as parts would mean asking every volume about every
// locus so that all but one could answer "not mine".

// StoreManifestFile is the marker that makes a directory an archive.
//
// For a while it was gtset.json.gz, named for the CLI while that was called
// gtset; the project is gtstore again, and so is the marker. Only the file
// name changed -- its contents and StoreManifestVersion did not -- so an
// archive bound in that time still opens; see PreviousStoreManifestFile.
const StoreManifestFile = "gtstore.json.gz"

// PreviousStoreManifestFile is the archive marker's name while the CLI was
// called gtset. It is read when StoreManifestFile is absent and never written,
// and WriteStoreManifest removes it once the current marker is in place, so an
// archive is moved back to gtstore.json.gz by the next bind or attach and no
// store has to be converted again for a file name. When both exist the current
// one wins.
const PreviousStoreManifestFile = "gtset.json.gz"

// StoreManifestVersion is the format version this package writes.
//
// 2 is the gtstore rename: the marker became gtstore.json.gz (for a while
// gtset.json.gz, same contents, see PreviousStoreManifestFile) and the Parquet
// metadata keys moved from cgkit.* to gtstore.*. Nothing older is read; a
// store from before it is reconverted (see LegacyStoreMarker).
const StoreManifestVersion = 2

// LegacyStoreMarker is the archive marker from before the gtstore rename.
// It is never read, only recognised, so a store from that era is refused by
// name rather than reported as an unrecognisable path.
const LegacyStoreMarker = "varstore.json.gz"

// ErrLegacyStore reports data written before the gtstore rename.
var ErrLegacyStore = errors.New("written before the varstore -> gtstore rename; reconvert it with gtstore")

// checkLegacyStore returns ErrLegacyStore when base holds the pre-rename
// archive marker and not the current one.
func checkLegacyStore(ctx context.Context, base string) error {
	base = TrimStoreSuffix(base)
	if tableExists(ctx, joinStore(base, LegacyStoreMarker)) && !tableExists(ctx, StoreManifestPath(base)) &&
		!tableExists(ctx, joinStore(base, PreviousStoreManifestFile)) {
		return fmt.Errorf("%s: %w", base, ErrLegacyStore)
	}
	return nil
}

// StoreManifest describes an archive and the agreement its volumes are held to.
type StoreManifest struct {
	FormatVersion int    `json:"format_version"`
	Complete      bool   `json:"complete"`
	Created       string `json:"created"`
	Program       string `json:"program,omitempty"`
	Command       string `json:"command,omitempty"`

	// Meta is what the caller said the archive IS, as for a volume.
	Meta map[string]string `json:"meta,omitempty"`

	// Samples is the roster every volume must hold, in order.
	//
	// RECORDED ONCE, HERE, and this is the authority rather than a summary. A
	// store whose volumes disagreed about who is in it would answer a query with
	// a different population per chromosome, and no caller could see that from
	// the outside.
	Samples []string `json:"samples"`

	// Params are the conversion settings every volume must share. A volume
	// converted under a different depth gate does not mean the same thing by
	// "callable", and a query spanning both would be comparing two claims.
	Params ManifestParams `json:"params"`

	Volumes []VolumeInfo `json:"volumes"`

	// RefBlockSamples are the samples whose gVCF fragments were attached, when
	// every volume records the same list -- which an attach run always writes.
	// When they differ (a replace that died partway, or a blocks-only volume made
	// by a later replace) this is nil and each VolumeInfo carries its own, so the
	// disagreement is visible rather than averaged away. Nil also when no volume
	// recorded a list. See VolumeManifest.RefBlockSamples.
	RefBlockSamples *[]string `json:"ref_block_samples,omitempty"`
}

// VolumeInfo is one volume of an archive.
type VolumeInfo struct {
	// Name locates the volume. A bare name is relative to the store directory,
	// which keeps an archive one thing to copy, move or delete; a locator with a
	// scheme is used as given, so volumes may live apart when they must.
	Name string `json:"name"`

	// Chroms are the chromosomes this volume holds, and they must not overlap
	// another volume's -- a locus has to have exactly one volume that can
	// answer it.
	Chroms []string `json:"chroms"`

	Sites int64 `json:"sites"`
	Calls int64 `json:"calls"`

	// RefBlockSamples is this volume's own VolumeManifest.RefBlockSamples,
	// recorded only when the volumes disagree; see StoreManifest.RefBlockSamples.
	RefBlockSamples *[]string `json:"ref_block_samples,omitempty"`
}

// GTStore reads a collection of volumes as one.
//
// Volumes open LAZILY and at most once: a chr22 query opens one volume, not
// twenty-five. Each is verified against the store's declared agreement as it
// opens, so drift is caught when a volume is first read rather than requiring
// every manifest to be fetched up front -- which would undo the laziness.
type GTStore struct {
	base string
	man  *StoreManifest

	// byChrom maps a canonical chromosome to the volume index holding it.
	byChrom map[string]int

	mu     sync.Mutex
	opened []*ParquetVolume
	once   []*sync.Once
	errs   []error
}

// OpenStore opens an archive, reading only its manifest.
func OpenStore(ctx context.Context, base string) (*GTStore, error) {
	base = TrimStoreSuffix(base)
	man, err := readStoreManifest(ctx, base)
	if err != nil {
		if lerr := checkLegacyStore(ctx, base); lerr != nil {
			return nil, lerr
		}
		return nil, err
	}
	if man.FormatVersion < StoreManifestVersion {
		return nil, fmt.Errorf("%s (store format %d): %w", base, man.FormatVersion, ErrLegacyStore)
	}
	if man.FormatVersion > StoreManifestVersion {
		return nil, fmt.Errorf("%s was written by a newer gtstore (store format %d, "+
			"this build understands %d); upgrade to read it",
			base, man.FormatVersion, StoreManifestVersion)
	}
	if !man.Complete {
		return nil, fmt.Errorf("%s: the store manifest is not marked complete; the store was not finished", base)
	}

	s := &GTStore{
		base: base, man: man,
		byChrom: map[string]int{},
		opened:  make([]*ParquetVolume, len(man.Volumes)),
		once:    make([]*sync.Once, len(man.Volumes)),
		errs:    make([]error, len(man.Volumes)),
	}
	for i := range man.Volumes {
		s.once[i] = &sync.Once{}
		for _, c := range man.Volumes[i].Chroms {
			k := CanonKey(c)
			if prev, dup := s.byChrom[k]; dup {
				return nil, fmt.Errorf(
					"%s: %s is held by both %s and %s; a store's volumes must not overlap, "+
						"or a locus has two answers and no rule for choosing",
					base, c, man.Volumes[prev].Name, man.Volumes[i].Name)
			}
			s.byChrom[k] = i
		}
	}
	return s, nil
}

// IsStore reports whether a locator names an archive rather than a bare volume.
func IsStore(ctx context.Context, base string) bool {
	_, err := readStoreManifest(ctx, TrimStoreSuffix(base))
	return err == nil
}

// Samples is the roster, from the store manifest.
func (s *GTStore) Samples() ([]string, error) { return s.man.Samples, nil }

// StoreManifest returns the archive's own manifest.
func (s *GTStore) StoreManifest() *StoreManifest { return s.man }

// The capability surface an archive shares with a single volume.
//
// WITHOUT THESE AN ARCHIVE LOOKS EMPTY, and silently. Callers ask a store what
// it captured through interface assertions -- `interface{ InfoFields() []InfoField }`
// and friends -- because the Store interface deliberately does not carry them.
// An archive that lacked the methods failed every assertion and answered "this
// store captured nothing", which is indistinguishable from a conversion that
// really did capture nothing. A registration reading it would record no INFO
// fields for a store holding R2 and TYPED, and every later question about how a
// site was arrived at would be refused for the wrong reason.
//
// They come from the archive's own manifest rather than from a volume, because
// BuildStore copies the first volume's Params up and agrees() holds every other
// volume to them. So this answers without opening anything, and cannot disagree
// with the volumes it fronts.

// InfoFields reports the INFO fields captured into the sites catalog.
func (s *GTStore) InfoFields() []InfoField { return s.man.Params.Info }

// FormatFields reports the FORMAT fields captured onto the calls.
func (s *GTStore) FormatFields() []FormatField { return s.man.Params.Format }

// HasRefBlocks reports whether this archive carries genomic block spans, and so
// whether it can answer about positions absent from the sites catalog.
func (s *GTStore) HasRefBlocks() bool { return s.man.Params.RefBlocks }

// MaxGap is non-zero only for an archive whose blocks were merged across gaps by
// an older version, and so may claim bases never assayed. See ManifestParams.MaxGap.
func (s *GTStore) MaxGap() int32 { return s.man.Params.MaxGap }

// RefBlockSamples returns the samples whose gVCF fragments were attached, and
// whether that is known for the whole store. It is not known when the store has
// no ref_blocks, when they were attached before the list was recorded, or when
// the volumes disagree -- StoreManifest().Volumes then carries each list.
func (s *GTStore) RefBlockSamples() ([]string, bool) {
	if s.man.RefBlockSamples == nil {
		return nil, false
	}
	return *s.man.RefBlockSamples, true
}

// SitesInfo walks every volume's catalog, yielding each site's stated
// provenance. Volumes are visited in the order they were declared, which is the
// order Sites uses, so a caller sees one archive-wide pass.
func (s *GTStore) SitesInfo(fn func(Site, InfoRow) bool) error {
	for i := range s.man.Volumes {
		st, err := s.openVolumeAt(i)
		if err != nil {
			return err
		}
		stop := false
		if err := st.SitesInfo(func(site Site, info InfoRow) bool {
			if !fn(site, info) {
				stop = true
				return false
			}
			return true
		}); err != nil {
			return err
		}
		if stop {
			return nil
		}
	}
	return nil
}

// Close releases every volume that was opened.
func (s *GTStore) Close() error {
	s.mu.Lock()
	defer s.mu.Unlock()
	var errs []string
	for _, m := range s.opened {
		if m == nil {
			continue
		}
		if err := m.Close(); err != nil {
			errs = append(errs, err.Error())
		}
	}
	if len(errs) > 0 {
		return fmt.Errorf("closing store %s: %s", s.base, strings.Join(errs, "; "))
	}
	return nil
}

// volume opens the store holding a chromosome, or reports that none does.
func (s *GTStore) volume(chrom string) (*ParquetVolume, bool, error) {
	i, ok := s.byChrom[CanonKey(chrom)]
	if !ok {
		// Not an error: an archive covering the autosomes asked about chrM answers
		// "nothing here", which is NotAssayed and not a failure.
		return nil, false, nil
	}
	st, err := s.openVolumeAt(i)
	if err != nil {
		return nil, false, err
	}
	return st, true, nil
}

func (s *GTStore) openVolumeAt(i int) (*ParquetVolume, error) {
	s.once[i].Do(func() {
		m := s.man.Volumes[i]
		locator := m.Name
		if !strings.Contains(locator, "://") && !strings.HasPrefix(locator, "/") {
			locator = joinStore(s.base, locator)
		}
		st, err := OpenParquetContext(context.Background(), locator)
		if err != nil {
			s.errs[i] = fmt.Errorf("opening volume %s: %w", m.Name, err)
			return
		}
		if err := s.agrees(m, st); err != nil {
			st.Close()
			s.errs[i] = err
			return
		}
		s.mu.Lock()
		s.opened[i] = st
		s.mu.Unlock()
	})
	return s.opened[i], s.errs[i]
}

// agrees holds a volume to what the store declares.
//
// CHECKED AS THE MEMBER OPENS, not at OpenStore, so a chr22 query still opens one
// volume. The store manifest is the authority and each volume is measured against
// it -- which catches a volume swapped in from another conversion, the case that
// would otherwise answer with a different population for one chromosome and
// nothing to show for it.
func (s *GTStore) agrees(m VolumeInfo, st *ParquetVolume) error {
	got, err := st.Samples()
	if err != nil {
		return err
	}
	if len(got) != len(s.man.Samples) {
		return fmt.Errorf(
			"volume %s holds %d samples but the store declares %d; a query spanning it "+
				"would answer with a different population for those chromosomes",
			m.Name, len(got), len(s.man.Samples))
	}
	for i := range got {
		if got[i] != s.man.Samples[i] {
			return fmt.Errorf(
				"volume %s has %q where the store declares %q at position %d; "+
					"genotype columns are positional and a mismatch attributes calls to the wrong person",
				m.Name, got[i], s.man.Samples[i], i)
		}
	}
	if mm := st.VolumeManifest(); mm != nil {
		if mm.Params.MinDP != s.man.Params.MinDP {
			return fmt.Errorf(
				"volume %s was converted at --min-dp %d but the store declares %d; "+
					"they do not mean the same thing by callable",
				m.Name, mm.Params.MinDP, s.man.Params.MinDP)
		}
		if !sameInfo(mm.Params.Info, s.man.Params.Info) {
			return fmt.Errorf(
				"volume %s captured INFO %s but the store declares %s; the archive answers "+
					"for one set of captured fields, and a volume holding another would report "+
					"a site as unmeasured only because nobody asked it that question",
				m.Name, infoNames(mm.Params.Info), infoNames(s.man.Params.Info))
		}
		if mm.Params.RefBlocks != s.man.Params.RefBlocks {
			return fmt.Errorf(
				"volume %s %s coverage blocks but the store declares %s; a partly covered "+
					"archive would answer off-catalog for some chromosomes and not others, "+
					"which moves a denominator by which chromosome was asked about",
				m.Name, hasWord(mm.Params.RefBlocks), hasWord(s.man.Params.RefBlocks))
		}
		if !sameBands(mm.Params.DepthBands, s.man.Params.DepthBands) {
			return fmt.Errorf(
				"volume %s was banded %v but the store declares %v; a recorded depth "+
					"means a different span in each",
				m.Name, mm.Params.DepthBands, s.man.Params.DepthBands)
		}
	}
	return nil
}

func sameBands(a, b []int32) bool {
	if len(a) != len(b) {
		return false
	}
	for i := range a {
		if a[i] != b[i] {
			return false
		}
	}
	return true
}

// Chroms lists every chromosome the store can answer about, in volume order.
func (s *GTStore) Chroms() []string {
	var out []string
	for _, m := range s.man.Volumes {
		out = append(out, m.Chroms...)
	}
	sort.Strings(out)
	return out
}

// StoreManifestPath is the store's marker file.
func StoreManifestPath(base string) string { return joinStore(base, StoreManifestFile) }

// readStoreManifest reads a store's manifest, and fails cleanly when the locator is
// not an archive.
func readStoreManifest(ctx context.Context, base string) (*StoreManifest, error) {
	locator := StoreManifestPath(base)
	src, err := iosource.Open(ctx, locator)
	if err != nil {
		// An archive bound while the CLI was called gtset carries the same
		// manifest as gtset.json.gz. Only tried when the current one is absent, so
		// a current archive costs no extra request.
		prev := joinStore(base, PreviousStoreManifestFile)
		psrc, perr := iosource.Open(ctx, prev)
		if perr != nil {
			return nil, err
		}
		src, locator = psrc, prev
	}
	defer src.Close()
	size, err := src.Size()
	if err != nil {
		return nil, err
	}
	zr, err := gzip.NewReader(io.NewSectionReader(src, 0, size))
	if err != nil {
		return nil, fmt.Errorf("reading %s: %w", locator, err)
	}
	defer zr.Close()
	var m StoreManifest
	if err := json.NewDecoder(zr).Decode(&m); err != nil {
		return nil, fmt.Errorf("reading %s: %w", locator, err)
	}
	return &m, nil
}

// WriteStoreManifest writes a store's manifest through a sink.
//
// LAST, like a store's, and for the same reason: it is the completion marker.
// An archive whose manifest exists is one whose volumes were all written, and
// that appeared first would vouch for volumes that may not be there.
func WriteStoreManifest(base string, m StoreManifest) error {
	sink, err := OpenSink(base)
	if err != nil {
		return err
	}
	f, err := sink.Create(StoreManifestFile)
	if err != nil {
		return fmt.Errorf("creating the store manifest in %s: %w", sink.Describe(), err)
	}
	zw := gzip.NewWriter(f)
	enc := json.NewEncoder(zw)
	enc.SetIndent("", "  ")
	if err := enc.Encode(m); err != nil {
		f.Close()
		return fmt.Errorf("encoding store manifest: %w", err)
	}
	if err := zw.Close(); err != nil {
		f.Close()
		return fmt.Errorf("compressing store manifest: %w", err)
	}
	if err := f.Close(); err != nil {
		return err
	}
	// The current marker is in place, so the archive's manifest under its
	// former name is now only a stale copy. Removing it is tidiness, not
	// correctness -- the current name always wins on read -- so a failure
	// here does not fail a write that succeeded.
	_ = sink.Remove(PreviousStoreManifestFile)
	return nil
}

// BuildStore describes an archive over volumes that already exist, verifying that they
// agree before writing anything.
//
// SEPARATE FROM CONVERSION on purpose. A whole-genome callset arrives as one
// VCF per chromosome and is converted one store at a time -- often on different
// machines, often days apart -- so the store is assembled from finished stores
// rather than produced by a single run. It also means an archive can be rebuilt, or
// a volume replaced, without reconverting anything.
func BuildStore(ctx context.Context, base string, volumes []string, program, command string) (*StoreManifest, error) {
	if len(volumes) == 0 {
		return nil, fmt.Errorf("an archive needs at least one volume")
	}
	man := StoreManifest{
		FormatVersion: StoreManifestVersion,
		Complete:      true,
		Created:       time.Now().UTC().Format(time.RFC3339),
		Program:       program,
		Command:       command,
	}
	seen := map[string]string{}
	for i, locator := range volumes {
		full := locator
		if !strings.Contains(full, "://") && !strings.HasPrefix(full, "/") {
			full = joinStore(base, full)
		}
		st, err := OpenParquetContext(ctx, full)
		if err != nil {
			return nil, fmt.Errorf("reading prospective volume %s: %w", locator, err)
		}
		samples, err := st.Samples()
		if err != nil {
			st.Close()
			return nil, err
		}
		sm := st.VolumeManifest()

		if i == 0 {
			man.Samples = append([]string{}, samples...)
			if sm != nil {
				man.Params = sm.Params
			}
		} else {
			// THE AGREEMENT IS ESTABLISHED HERE, once, rather than rediscovered
			// on every query. An archive that could not be built is better than one
			// that answers differently per chromosome.
			if err := agreeWith(man, locator, samples, sm); err != nil {
				st.Close()
				return nil, err
			}
		}

		var chroms []string
		for _, c := range sm.Chromosomes {
			if prev, dup := seen[CanonKey(c.Name)]; dup {
				st.Close()
				return nil, fmt.Errorf(
					"%s and %s both hold %s; a store's volumes must not overlap, or a locus "+
						"has two answers and no rule for choosing", prev, locator, c.Name)
			}
			seen[CanonKey(c.Name)] = locator
			chroms = append(chroms, c.Name)
		}
		sort.Strings(chroms)

		var sites, calls int64
		if sm != nil {
			sites, calls = sm.Counts.Sites, sm.Counts.Calls
		}
		info := VolumeInfo{Name: locator, Chroms: chroms, Sites: sites, Calls: calls}
		if sm != nil {
			info.RefBlockSamples = sm.RefBlockSamples
		}
		man.Volumes = append(man.Volumes, info)
		st.Close()
	}
	hoistRefBlockSamples(&man)
	return &man, nil
}

// hoistRefBlockSamples states the attached-sample list once, at the archive,
// when every volume agrees on it, and otherwise leaves each volume's own list in
// place. Ten thousand names repeated per volume would be most of the manifest.
func hoistRefBlockSamples(man *StoreManifest) {
	first := man.Volumes[0].RefBlockSamples
	if first == nil {
		return
	}
	for _, v := range man.Volumes[1:] {
		if v.RefBlockSamples == nil || !slices.Equal(*v.RefBlockSamples, *first) {
			return
		}
	}
	man.RefBlockSamples = first
	for i := range man.Volumes {
		man.Volumes[i].RefBlockSamples = nil
	}
}

func agreeWith(man StoreManifest, locator string, samples []string, sm *VolumeManifest) error {
	if len(samples) != len(man.Samples) {
		return fmt.Errorf(
			"%s holds %d samples but the store's first volume holds %d; an archive answers one "+
				"population, not a different one per chromosome",
			locator, len(samples), len(man.Samples))
	}
	for i := range samples {
		if samples[i] != man.Samples[i] {
			return fmt.Errorf(
				"%s has %q where the first volume has %q at position %d; genotype columns "+
					"are positional and a mismatch attributes calls to the wrong person",
				locator, samples[i], man.Samples[i], i)
		}
	}
	if sm == nil {
		return nil
	}
	if sm.Params.MinDP != man.Params.MinDP {
		return fmt.Errorf(
			"%s was converted at --min-dp %d but the store is %d; they do not mean the same "+
				"thing by callable", locator, sm.Params.MinDP, man.Params.MinDP)
	}
	if !sameBands(sm.Params.DepthBands, man.Params.DepthBands) {
		return fmt.Errorf(
			"%s was banded %v but the store is %v; a recorded depth means a different span in each",
			locator, sm.Params.DepthBands, man.Params.DepthBands)
	}
	return nil
}

// sameInfo reports whether two captures name the same fields, in any order.
func sameInfo(a, b []InfoField) bool {
	if len(a) != len(b) {
		return false
	}
	seen := map[string]string{}
	for _, f := range a {
		seen[f.Name] = f.Column
	}
	for _, f := range b {
		if col, ok := seen[f.Name]; !ok || col != f.Column {
			return false
		}
	}
	return true
}

func infoNames(fs []InfoField) string {
	if len(fs) == 0 {
		return "nothing"
	}
	out := make([]string, 0, len(fs))
	for _, f := range fs {
		out = append(out, f.Name)
	}
	sort.Strings(out)
	return strings.Join(out, ",")
}

func hasWord(b bool) string {
	if b {
		return "holds"
	}
	return "holds no"
}
