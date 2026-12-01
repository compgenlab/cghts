package htsio_test

import (
	"fmt"
	"math/rand/v2"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/compgenlab/cghts/htsio"
	"github.com/compgenlab/cghts/htsio/bam"
	"github.com/compgenlab/cghts/htsio/cram"
	"github.com/compgenlab/cghts/htsio/sam"
	"github.com/compgenlab/cghts/internal/kgdata"
)

// Real reads: the 1000 Genomes HG00096 fixture (internal/kgdata), fetched
// and cached on first use. These tests run only when CGHTS_REAL_DATA is set,
// which CI does on pushes to main and on tags.
// Generated records test the cases someone listed; real ones carry what
// aligners and sequencers actually produce -- Illumina quality profiles,
// which steer htslib's codec choices, SRA read names, bwa's SA/XA/MD tags,
// supplementary alignments -- through every format, both ways, and through
// region queries, all against samtools.

// cghts reads the fixture BAM, and CRAM samtools writes from it in every
// version, exactly as samtools reads them.
func TestRealDataReadMatchesSamtools(t *testing.T) {
	needSamtools(t)
	kg := kgdata.Get(t)
	kgBAM, kgRef := kg.BAM, kg.Ref
	ref := kgRef
	dir := t.TempDir()
	files := map[string]string{"bam": kgBAM}
	for _, v := range []struct{ name, opt string }{
		{"cram2.1", "version=2.1"}, {"cram3.0", "version=3.0"}, {"cram3.1", "version=3.1"}, {"cram3.1-archive", "archive"},
	} {
		out := filepath.Join(dir, v.name+".cram")
		args := []string{"view", "--no-PG", "-C", "-T", ref, "--output-fmt-option", v.opt, "-o", out, kgBAM}
		if v.opt == "archive" {
			args = append(args[:len(args)-1], "--output-fmt-option", "version=3.1", kgBAM)
		}
		samtools(t, args...)
		files[v.name] = out
	}
	for name, path := range files {
		t.Run(name, func(t *testing.T) {
			_, recs := readCghtsWith(t, kgRef, path)
			var got []string
			for _, r := range recs {
				got = append(got, r.String())
			}
			sameLines(t, name, got, viewWith(t, kgRef, path))
		})
	}
}

// cghts writes the fixture's records as SAM, BAM and CRAM in every version,
// and samtools reads back the records it was given (allowing only for what
// CRAM cannot hold, as for the generated records).
func TestRealDataWriteMatchesSamtools(t *testing.T) {
	needSamtools(t)
	kg := kgdata.Get(t)
	kgBAM, kgRef := kg.BAM, kg.Ref
	ref := kgRef
	h, recs := readCghtsWith(t, kgRef, kgBAM)
	want := viewWith(t, kgRef, kgBAM)
	type writer = func(string, *htsio.SamHeader) (interface {
		Write(*htsio.SamRecord) error
		Close() error
	}, error)
	for _, f := range []struct {
		name string
		w    writer
	}{
		{"sam", func(p string, h *htsio.SamHeader) (interface {
			Write(*htsio.SamRecord) error
			Close() error
		}, error) {
			return sam.NewWriter(p, h)
		}},
		{"bam", func(p string, h *htsio.SamHeader) (interface {
			Write(*htsio.SamRecord) error
			Close() error
		}, error) {
			return bam.NewWriter(p, h)
		}},
		{"cram2.1", cramWriterRPS(ref, cram.V2, 10000)},
		{"cram3.0", cramWriterRPS(ref, cram.V3, 10000)},
		{"cram3.1", cramWriterRPS(ref, cram.V31, 10000)},
		{"cram3.1-small-slices", cramWriterRPS(ref, cram.V31, 300)},
	} {
		t.Run(f.name, func(t *testing.T) {
			out := filepath.Join(t.TempDir(), "out")
			w, err := f.w(out, h)
			if err != nil {
				t.Fatal(err)
			}
			for _, r := range recs {
				if err := w.Write(r); err != nil {
					t.Fatal(err)
				}
			}
			if err := w.Close(); err != nil {
				t.Fatal(err)
			}
			if f.name != "sam" {
				if o, err := exec.Command("samtools", "quickcheck", "-vvv", out).CombinedOutput(); err != nil {
					t.Fatalf("samtools quickcheck: %v\n%s", err, o)
				}
			}
			got, exp := viewWith(t, kgRef, out), want
			if strings.HasPrefix(f.name, "cram") {
				got, exp = cramCanHold(got, f.name == "cram2.1"), cramCanHold(exp, f.name == "cram2.1")
			}
			sameLines(t, f.name, got, exp)
		})
	}
}

// Region queries on the fixture BAM, and on an indexed CRAM samtools wrote
// from it, return exactly samtools view's records.
func TestRealDataQueryMatchesSamtools(t *testing.T) {
	needSamtools(t)
	kg := kgdata.Get(t)
	kgBAM, kgRef := kg.BAM, kg.Ref
	ref := kgRef
	crm := filepath.Join(t.TempDir(), "kg.cram")
	samtools(t, "view", "--no-PG", "-C", "-T", ref, "-o", crm, kgBAM)
	samtools(t, "index", crm)
	n := 80
	if testing.Short() {
		n = 20
	}
	for name, path := range map[string]string{"bam": kgBAM, "cram": crm} {
		t.Run(name, func(t *testing.T) {
			rd, err := htsio.NewSamReader(path, htsio.NewSamReaderOpts().RefPath(ref))
			if err != nil {
				t.Fatal(err)
			}
			defer rd.Close()
			r := rand.New(rand.NewPCG(51, 52))
			for range n {
				s := r.IntN(kgdata.Length)
				e := min(kgdata.Length, s+1+r.IntN(5000))
				region := fmt.Sprintf("%s:%d-%d", kgdata.Contig, s+1, e)
				want := viewWith(t, kgRef, path, region)
				it, err := rd.Query(kgdata.Contig, s, e)
				if err != nil {
					t.Fatal(err)
				}
				var got []string
				for rec, err := range it {
					if err != nil {
						t.Fatal(err)
					}
					got = append(got, rec.String())
				}
				sameLines(t, region, got, want)
			}
		})
	}
}
