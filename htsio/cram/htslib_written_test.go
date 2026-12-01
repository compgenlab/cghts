package cram

import (
	"fmt"

	"github.com/compgenlab/cghts/htsio"
	_ "github.com/compgenlab/cghts/htsio/sam"
	"math/rand/v2"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

// correlatedSAM builds a SAM on testdata/ref.fa whose qualities drift the way
// real ones do -- each depends on the one before -- which is what makes
// htslib choose order-1 rANS for the QS block in CRAM 3.0. Order-0 data, as
// random qualities are, never exercises the order-1 codec at all.
func correlatedSAM(t *testing.T) string {
	t.Helper()
	raw, err := os.ReadFile("testdata/ref.fa")
	if err != nil {
		t.Fatal(err)
	}
	var ref strings.Builder
	for _, l := range strings.Split(string(raw), "\n") {
		if strings.HasPrefix(l, ">") {
			if ref.Len() > 0 {
				break
			}
			continue
		}
		ref.WriteString(strings.TrimSpace(l))
	}
	r := rand.New(rand.NewPCG(15, 16))
	var b strings.Builder
	b.WriteString("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:50000\n@RG\tID:rg1\tSM:s1\n")
	seq := ref.String()
	qual := func() string {
		var q strings.Builder
		v := 38
		for range 100 {
			v = max(2, min(40, v+[]int{0, 0, 0, -1, 1, -2}[r.IntN(6)]))
			q.WriteByte(byte(33 + v))
		}
		return q.String()
	}
	// Every tag type, on some records: a string with a space and a colon,
	// hex, each B-array subtype, negative and wide integers, a float, a char.
	tags := "\tXZ:Z:a b:c\tXH:H:1AE301\tXb:B:c,-128,127\tXB:B:S,0,65535\tXi:B:i,-5,7\tXf:B:f,0.5,-1.25" +
		"\tXn:i:-70000\tXI:i:4294967295\tXF:f:3.5\tXA:A:q\tRG:Z:rg1"
	for i := range 6000 {
		p := 1 + i*15
		name := fmt.Sprintf("r%05d", i)
		extra := "\tNM:i:0"
		if i%7 == 0 {
			extra += tags
		}
		switch {
		case i%50 == 1 && i+3 < 6000:
			// A pair whose mate is three records on, in the same slice:
			// CRAM links it (attached) rather than storing mate fields.
			mp := 1 + (i+3)*15
			fmt.Fprintf(&b, "%s\t99\tchr1\t%d\t60\t100M\t=\t%d\t%d\t%s\t%s%s\n", name, p, mp, mp+99-p+1, seq[p-1:p+99], qual(), extra)
		case i%50 == 4 && i >= 3:
			op := 1 + (i-3)*15
			fmt.Fprintf(&b, "r%05d\t147\tchr1\t%d\t60\t100M\t=\t%d\t%d\t%s\t%s%s\n", i-3, p, op, -(p + 99 - op + 1), seq[p-1:p+99], qual(), extra)
		case i%50 == 9:
			// A pair split across references: stored detached, mate fields
			// (and MF) in the record. The mate is unmapped half the time.
			flag, mflag := 97, 145
			if i%100 == 9 {
				flag, mflag = 73, 133
			}
			_ = mflag
			fmt.Fprintf(&b, "%s\t%d\tchr1\t%d\t60\t100M\tchr2\t%d\t0\t%s\t%s%s\n", name, flag, p, 1+i%40000, seq[p-1:p+99], qual(), extra)
		default:
			fmt.Fprintf(&b, "%s\t%d\tchr1\t%d\t60\t100M\t*\t0\t0\t%s\t%s%s\n", name, []int{0, 16}[i%2], p, seq[p-1:p+99], qual(), extra)
		}
	}
	// An unmapped pair, unplaced, at the end.
	fmt.Fprintf(&b, "u1\t77\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\tIIIIIIII\nu1\t141\t*\t0\t0\t*\t*\t0\t0\tGGGGCCCC\tJJJJJJJJ\n")
	path := filepath.Join(t.TempDir(), "in.sam")
	if err := os.WriteFile(path, []byte(b.String()), 0o644); err != nil {
		t.Fatal(err)
	}
	return path
}

// A CRAM that samtools wrote, in each version and with the archive codecs,
// reads through cghts as exactly the records samtools prints for it.
func TestReadHtslibCRAMMatchesSamtools(t *testing.T) {
	needSamtools(t)
	sam := correlatedSAM(t)
	ref, _ := filepath.Abs("testdata/ref.fa")
	for _, opts := range [][]string{
		{"version=2.1"},
		{"version=3.0"},
		{"version=3.1"},
		{"version=3.1", "archive"},
	} {
		t.Run(strings.Join(opts, ","), func(t *testing.T) {
			cram := filepath.Join(t.TempDir(), "hts.cram")
			args := []string{"view", "-C", "-T", ref, "-o", cram}
			for _, o := range opts {
				args = append(args, "--output-fmt-option", o)
			}
			if out, err := exec.Command("samtools", append(args, sam)...).CombinedOutput(); err != nil {
				t.Fatalf("samtools %v: %v\n%s", args, err, out)
			}
			out, err := exec.Command("samtools", "view", "--input-fmt-option", "decode_md=0", "-T", ref, cram).Output()
			if err != nil {
				t.Fatal(err)
			}
			want := strings.Split(strings.TrimRight(string(out), "\n"), "\n")

			rd, err := NewReader(cram, ref)
			if err != nil {
				t.Fatal(err)
			}
			defer rd.Close()
			i := 0
			for rec, err := range rd.Records() {
				if err != nil {
					t.Fatal(err)
				}
				if i >= len(want) {
					t.Fatalf("cghts read more than samtools's %d records", len(want))
				}
				if got := rec.String(); got != want[i] {
					t.Fatalf("record %d differs from samtools:\n cghts    %s\n samtools %s", i, got, want[i])
				}
				i++
			}
			if i != len(want) {
				t.Fatalf("cghts read %d records, samtools %d", i, len(want))
			}
		})
	}
}

// The same records written by cghts, in each CRAM version, are to samtools
// exactly the records as SAM: pairs attached and detached, every tag type.
func TestWriteRichCRAMMatchesSamtools(t *testing.T) {
	needSamtools(t)
	sam := correlatedSAM(t)
	rd, err := htsio.NewSamReader(sam)
	if err != nil {
		t.Fatal(err)
	}
	header, err := rd.Header()
	if err != nil {
		t.Fatal(err)
	}
	var records []*htsio.SamRecord
	for rec, err := range rd.Records() {
		if err != nil {
			t.Fatal(err)
		}
		records = append(records, rec)
	}
	rd.Close()
	for _, v := range []struct {
		name string
		ver  Version
	}{{"v2.1", V2}, {"v3.0", V3}, {"v3.1", V31}} {
		t.Run(v.name, func(t *testing.T) {
			cramFile := filepath.Join(t.TempDir(), "cghts.cram")
			w, err := NewWriter(cramFile, header, NewWriterOpts().SetVersion(v.ver).Reference("testdata/ref.fa").RecordsPerSlice(1000))
			if err != nil {
				t.Fatal(err)
			}
			for _, rec := range records {
				if err := w.Write(rec); err != nil {
					t.Fatal(err)
				}
			}
			if err := w.Close(); err != nil {
				t.Fatal(err)
			}
			samtoolsAgrees(t, cramFile, "testdata/ref.fa", header, records)
		})
	}
}

// Region queries on a CRAM samtools wrote and indexed return exactly samtools
// view's records for the region: reads spliced across tens of kilobases,
// with long deletions, soft clips and insertions, and unmapped reads placed
// beside their mates, queried inside introns, on the first base of a placed
// read and at random.
func TestCRAMQueryMatchesSamtoolsSpans(t *testing.T) {
	needSamtools(t)
	raw, err := os.ReadFile("testdata/ref.fa")
	if err != nil {
		t.Fatal(err)
	}
	var ref strings.Builder
	for _, l := range strings.Split(string(raw), "\n")[1:] {
		if strings.HasPrefix(l, ">") {
			break
		}
		ref.WriteString(strings.TrimSpace(l))
	}
	seq := ref.String()
	r := rand.New(rand.NewPCG(17, 18))
	type rec struct {
		pos  int
		line string
	}
	var recs []rec
	nreads := 3000
	if testing.Short() {
		nreads = 800 // pull requests; pushes to main run the full set
	}
	for i := range nreads {
		cigar, span := "100M", 100
		switch i % 10 {
		case 1:
			n := 1000 + r.IntN(30000)
			cigar, span = fmt.Sprintf("50M%dN50M", n), 100+n
		case 2:
			d := 5 + r.IntN(2000)
			cigar, span = fmt.Sprintf("50M%dD50M", d), 100+d
		case 3:
			cigar, span = "20S60M20S", 60
		case 4:
			cigar, span = "40M20I40M", 80
		}
		p := 1 + r.IntN(len(seq)-span-1)
		bases := seq[p-1 : p-1+span]
		switch i % 10 {
		case 1, 2:
			bases = bases[:50] + bases[len(bases)-50:]
		case 3:
			bases = strings.Repeat("A", 20) + bases + strings.Repeat("C", 20)
		case 4:
			bases = bases[:40] + strings.Repeat("G", 20) + bases[40:]
		}
		q := strings.Repeat("I", len(bases))
		if i%25 == 0 {
			recs = append(recs,
				rec{p, fmt.Sprintf("m%04d\t73\tchr1\t%d\t60\t%s\t=\t%d\t0\t%s\t%s", i, p, cigar, p, bases, q)},
				rec{p, fmt.Sprintf("m%04d\t133\tchr1\t%d\t0\t*\t=\t%d\t0\t%s\t%s", i, p, p, bases, q)})
			continue
		}
		recs = append(recs, rec{p, fmt.Sprintf("q%04d\t0\tchr1\t%d\t60\t%s\t*\t0\t0\t%s\t%s", i, p, cigar, bases, q)})
	}
	var b strings.Builder
	b.WriteString("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:50000\n")
	for _, x := range recs {
		b.WriteString(x.line + "\n")
	}
	dir := t.TempDir()
	sam := filepath.Join(dir, "in.sam")
	os.WriteFile(sam, []byte(b.String()), 0o644)
	refPath, _ := filepath.Abs("testdata/ref.fa")
	cram := filepath.Join(dir, "sorted.cram")
	for _, args := range [][]string{
		{"sort", "--no-PG", "-O", "cram", "--reference", refPath, "-o", cram, sam},
		{"index", cram},
	} {
		if out, err := exec.Command("samtools", args...).CombinedOutput(); err != nil {
			t.Fatalf("samtools %v: %v\n%s", args, err, out)
		}
	}
	type region struct{ start, end int }
	var regions []region
	for _, x := range recs {
		if strings.Contains(x.line, "\t133\t") {
			regions = append(regions, region{x.pos - 1, x.pos})
		}
		if strings.Contains(x.line, "N50M") {
			regions = append(regions, region{x.pos - 1 + 5000, x.pos - 1 + 5010}) // inside the intron
		}
	}
	nregions := 150
	if testing.Short() {
		nregions = 40
	}
	for range nregions {
		s := r.IntN(100000)
		regions = append(regions, region{s, min(100000, s+1+r.IntN(5000))})
	}
	rd, err := NewReader(cram, refPath)
	if err != nil {
		t.Fatal(err)
	}
	defer rd.Close()
	for _, rg := range regions {
		out, err := exec.Command("samtools", "view", "--input-fmt-option", "decode_md=0", "-T", refPath, cram,
			fmt.Sprintf("chr1:%d-%d", rg.start+1, rg.end)).Output()
		if err != nil {
			t.Fatal(err)
		}
		want := strings.Split(strings.TrimRight(string(out), "\n"), "\n")
		if want[0] == "" {
			want = nil
		}
		it, err := rd.Query("chr1", rg.start, rg.end)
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
		if strings.Join(got, "\n") != strings.Join(want, "\n") {
			t.Fatalf("chr1:%d-%d: cghts %d records, samtools %d", rg.start+1, rg.end, len(got), len(want))
		}
	}
}
