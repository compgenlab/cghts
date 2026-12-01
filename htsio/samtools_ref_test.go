package htsio_test

import (
	"fmt"
	"github.com/compgenlab/cghts/internal/reftool"
	"maps"
	"math"
	"math/rand/v2"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"

	"github.com/compgenlab/cghts/htsio"
	"github.com/compgenlab/cghts/htsio/bam"
)

// The tests in this file check BAM reading, writing and region queries
// against samtools, the reference implementation, rather than against
// expectations written into the test: the same input goes through cghts and
// through samtools, and the records must be identical. They skip without
// samtools on PATH; CI installs it.

func needSamtools(t *testing.T) {
	t.Helper()
	reftool.Require(t, "samtools")
}

func samtools(t *testing.T, args ...string) string {
	t.Helper()
	out, err := exec.Command("samtools", args...).Output()
	if err != nil {
		msg := ""
		if ee, ok := err.(*exec.ExitError); ok {
			msg = string(ee.Stderr)
		}
		t.Fatalf("samtools %s: %v\n%s", strings.Join(args, " "), err, msg)
	}
	return string(out)
}

func lines(s string) []string {
	s = strings.TrimRight(s, "\n")
	if s == "" {
		return nil
	}
	return strings.Split(s, "\n")
}

// refSAM is a SAM file exercising what a BAM encodes: every tag type
// (including each integer width and each B-array subtype, at their limits),
// every CIGAR operation, a spliced read whose N spans many bins, soft and
// hard clips, a reverse-strand read, unmapped reads placed beside their mate
// and unplaced at the end, and records with SEQ or QUAL "*".
const refSAMHeader = "@HD\tVN:1.6\tSO:coordinate\n" +
	"@SQ\tSN:chr1\tLN:300000\n" +
	"@SQ\tSN:chr2\tLN:50000\n" +
	"@RG\tID:rg1\tSM:s1\n" +
	"@CO\ta comment line\n"

var refSAMRecords = []string{
	"r1\t99\tchr1\t100\t60\t10M\t=\t300\t210\tACGTACGTAC\tIIIIIIIIII\tAS:i:-5\tXA:A:z\tXc:i:-128\tXC:i:255\tXs:i:-32768\tXS:i:65535\tXi:i:-2147483648\tXI:i:4294967295\tXf:f:3.5\tXz:Z:a b:c\tXh:H:1AE301\tRG:Z:rg1",
	"r2\t0\tchr1\t150\t30\t3S4M2I3M1D2M2S\t*\t0\t0\tTTTACGTGGACGTAAG\t*\tBc:B:c,-128,127\tBC:B:C,0,255\tBs:B:s,-32768,32767\tBS:B:S,0,65535\tBi:B:i,-2147483648,2147483647\tBI:B:I,0,4294967295\tBf:B:f,0.5,-1.25",
	"r3\t16\tchr1\t200\t60\t5H5=1X4=5H\t*\t0\t0\tGGGGGCCCCC\t##########",
	"spliced\t0\tchr1\t250\t60\t20M60000N20M\t*\t0\t0\tACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\t*",
	"r1\t147\tchr1\t300\t60\t10M\t=\t100\t-210\tTTTTTTTTTT\tJJJJJJJJJJ",
	"pad\t0\tchr1\t400\t60\t4M2P4M\t*\t0\t0\tAAAACCCC\tIIIIIIII",
	"mateunm\t73\tchr1\t500\t60\t8M\t=\t500\t0\tACGTACGT\tIIIIIIII",
	"mateunm\t133\tchr1\t500\t0\t*\t=\t500\t0\tTTTTGGGG\tIIIIIIII",
	"noseq\t256\tchr2\t10\t0\t10M\t*\t0\t0\t*\t*",
	"c2\t0\tchr2\t49990\t60\t11M\t*\t0\t0\tACGTACGTACG\tIIIIIIIIIII",
	"unplaced\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII",
	"unplaced\t141\t*\t0\t0\t*\t*\t0\t0\tGGCC\tIIII",
}

// writeRefSAM writes the fixture and returns its path.
func writeRefSAM(t *testing.T) string {
	t.Helper()
	p := filepath.Join(t.TempDir(), "ref.sam")
	if err := os.WriteFile(p, []byte(refSAMHeader+strings.Join(refSAMRecords, "\n")+"\n"), 0o644); err != nil {
		t.Fatal(err)
	}
	return p
}

// cghtsLines reads a SAM or BAM through cghts and returns its records as SAM
// lines.
func cghtsLines(t *testing.T, path string) (*htsio.SamHeader, []string) {
	t.Helper()
	rd, err := htsio.NewSamReader(path)
	if err != nil {
		t.Fatal(err)
	}
	defer rd.Close()
	var out []string
	for rec, err := range rd.Records() {
		if err != nil {
			t.Fatal(err)
		}
		out = append(out, rec.String())
	}
	h, err := rd.Header()
	if err != nil {
		t.Fatal(err)
	}
	return h, out
}

// Reading: a BAM that samtools wrote reads, through cghts, as exactly the
// records samtools prints for it.
func TestBamReadMatchesSamtools(t *testing.T) {
	needSamtools(t)
	sam := writeRefSAM(t)
	hts := filepath.Join(t.TempDir(), "hts.bam")
	samtools(t, "view", "--no-PG", "-b", "-o", hts, sam)
	_, got := cghtsLines(t, hts)
	want := lines(samtools(t, "view", hts))
	if !slices.Equal(got, want) {
		t.Errorf("cghts reading a samtools BAM:\n got %s\nwant %s", strings.Join(got, "\n     "), strings.Join(want, "\n     "))
	}
}

// Writing: a BAM that cghts wrote from the SAM is, to samtools, the same file
// samtools writes from it -- header and every record -- and it passes
// samtools quickcheck.
func TestBamWriteMatchesSamtools(t *testing.T) {
	needSamtools(t)
	sam := writeRefSAM(t)
	dir := t.TempDir()
	hts := filepath.Join(dir, "hts.bam")
	samtools(t, "view", "--no-PG", "-b", "-o", hts, sam)

	h, _ := cghtsLines(t, sam)
	rd, err := htsio.NewSamReader(sam)
	if err != nil {
		t.Fatal(err)
	}
	defer rd.Close()
	ours := filepath.Join(dir, "cghts.bam")
	w, err := bam.NewWriter(ours, h)
	if err != nil {
		t.Fatal(err)
	}
	for rec, err := range rd.Records() {
		if err != nil {
			t.Fatal(err)
		}
		if err := w.Write(rec); err != nil {
			t.Fatal(err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}

	if out, err := exec.Command("samtools", "quickcheck", "-vvv", ours).CombinedOutput(); err != nil {
		t.Fatalf("samtools quickcheck rejects the cghts BAM: %v\n%s", err, out)
	}
	got, want := lines(samtools(t, "view", "-h", "--no-PG", ours)), lines(samtools(t, "view", "-h", "--no-PG", hts))
	if !slices.Equal(got, want) {
		t.Errorf("samtools reading the cghts BAM:\n got %s\nwant %s", strings.Join(got, "\n     "), strings.Join(want, "\n     "))
	}
	// flagstat reads every record's flags and placement.
	if a, b := samtools(t, "flagstat", ours), samtools(t, "flagstat", hts); a != b {
		t.Errorf("flagstat differs:\ncghts BAM:\n%s\nsamtools BAM:\n%s", a, b)
	}
}

// bigSortedBAM builds, with samtools, a coordinate-sorted and indexed BAM of
// many reads: short reads, reads with long deletions and N skips that span
// several bins, unmapped reads placed beside a mapped mate, and unplaced
// reads. index is "bai" or "csi".
func bigSortedBAM(t *testing.T, index string) (string, map[string]int) {
	t.Helper()
	r := rand.New(rand.NewPCG(7, 8))
	contigs := map[string]int{"chr1": 2_000_000, "chr2": 300_000, "chrM": 16_569}
	names := []string{"chr1", "chr2", "chrM"}
	if index == "csi" {
		// Past 2^29 bases, which BAI cannot address: the reason CSI exists.
		contigs["chrBig"] = 700_000_000
		names = append(names, "chrBig")
	}
	var b strings.Builder
	b.WriteString("@HD\tVN:1.6\n")
	for _, c := range names {
		fmt.Fprintf(&b, "@SQ\tSN:%s\tLN:%d\n", c, contigs[c])
	}
	seq := strings.Repeat("ACGT", 25)
	qual := strings.Repeat("I", 100)
	nreads := 20000
	if testing.Short() {
		nreads = 4000 // pull requests; pushes to main run the full set
	}
	for i := range nreads {
		c := names[r.IntN(len(names))]
		cigar, span := "100M", 100
		switch i % 50 {
		case 1:
			n := 1000 + r.IntN(min(150_000, contigs[c]/2)) // spans many 16 kb bins
			cigar, span = fmt.Sprintf("50M%dN50M", n), 100+n
		case 2:
			d := 10 + r.IntN(5000)
			cigar, span = fmt.Sprintf("50M%dD50M", d), 100+d
		case 3:
			cigar, span = "10S80M10S", 80
		}
		pos := 1 + r.IntN(contigs[c]-span)
		flag := []int{0, 16}[r.IntN(2)]
		fmt.Fprintf(&b, "q%05d\t%d\t%s\t%d\t60\t%s\t*\t0\t0\t%s\t%s\n", i, flag, c, pos, cigar, seq, qual)
		if i%200 == 0 { // a mate pair with an unmapped mate placed beside it
			fmt.Fprintf(&b, "m%05d\t73\t%s\t%d\t60\t100M\t=\t%d\t0\t%s\t%s\n", i, c, pos, pos, seq, qual)
			fmt.Fprintf(&b, "m%05d\t133\t%s\t%d\t0\t*\t=\t%d\t0\t%s\t%s\n", i, c, pos, pos, seq, qual)
		}
	}
	for i := range 50 {
		fmt.Fprintf(&b, "u%03d\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n", i, seq, qual)
	}
	dir := t.TempDir()
	sam := filepath.Join(dir, "in.sam")
	if err := os.WriteFile(sam, []byte(b.String()), 0o644); err != nil {
		t.Fatal(err)
	}
	out := filepath.Join(dir, "sorted.bam")
	samtools(t, "sort", "--no-PG", "-o", out, sam)
	if index == "csi" {
		samtools(t, "index", "-c", out)
	} else {
		samtools(t, "index", out)
	}
	return out, contigs
}

// Region queries return exactly the records samtools view returns for the
// same region, in the same order -- on the small fixtures and on a large BAM
// with reads spanning many bins, through a BAI and through a CSI.
func TestBamQueryMatchesSamtools(t *testing.T) {
	needSamtools(t)
	type region struct {
		ref        string
		start, end int // 0-based half-open
	}
	check := func(t *testing.T, path string, regions []region, minHits int) {
		rd, err := htsio.NewSamReader(path)
		if err != nil {
			t.Fatal(err)
		}
		defer rd.Close()
		nonEmpty := 0
		for _, rg := range regions {
			want := lines(samtools(t, "view", path, fmt.Sprintf("%s:%d-%d", rg.ref, rg.start+1, rg.end)))
			if len(want) > 0 {
				nonEmpty++
			}
			recs, err := rd.Query(rg.ref, rg.start, rg.end)
			if err != nil {
				t.Fatalf("Query %v: %v", rg, err)
			}
			var got []string
			for rec, err := range recs {
				if err != nil {
					t.Fatal(err)
				}
				got = append(got, rec.String())
			}
			if !slices.Equal(got, want) {
				t.Fatalf("%s:%d-%d: cghts %d records, samtools %d\n got %q\nwant %q", rg.ref, rg.start+1, rg.end, len(got), len(want), got, want)
			}
		}
		if nonEmpty < minHits {
			t.Fatalf("only %d of %d regions returned records; the fixture is not exercising queries", nonEmpty, len(regions))
		}
	}

	t.Run("fixtures", func(t *testing.T) {
		for _, f := range []string{"testdata/test.bam", "testdata/test_tags.bam"} {
			h, _ := cghtsLines(t, f)
			var regions []region
			for _, ref := range h.References() {
				for s := 0; s < min(ref.Length, 3000); s += 50 {
					regions = append(regions, region{ref.Name, s, s + 100}, region{ref.Name, s, s + 1})
				}
				regions = append(regions, region{ref.Name, 0, ref.Length})
			}
			check(t, f, regions, 1)
		}
	})
	for _, index := range []string{"bai", "csi"} {
		t.Run(index, func(t *testing.T) {
			path, contigs := bigSortedBAM(t, index)
			r := rand.New(rand.NewPCG(9, 10))
			var regions []region
			// Starting exactly on an unmapped read placed beside its mate: it
			// covers one base there, as htslib's bam_endpos says, and was
			// dropped when it covered none.
			for _, l := range lines(samtools(t, "view", "-f", "4", path)) {
				f := strings.Split(l, "\t")
				if f[2] != "*" {
					var p int
					fmt.Sscan(f[3], &p)
					regions = append(regions, region{f[2], p - 1, p + 50}, region{f[2], p - 1, p})
				}
			}
			names := slices.Sorted(maps.Keys(contigs)) // map order would vary the regions run to run
			for _, c := range names {
				n := contigs[c]
				regions = append(regions, region{c, 0, n}, region{c, 0, 1}, region{c, n - 50, n})
				nr := 120
				if testing.Short() {
					nr = 30
				}
				for range nr {
					s := r.IntN(n)
					w := 1 + r.IntN(20_000)
					if r.IntN(4) == 0 {
						w = 1 + r.IntN(n/5)
					}
					regions = append(regions, region{c, s, min(n, s+w)})
				}
			}
			check(t, path, regions, len(regions)/4)
		})
	}
}

// Float tags read from BAM and CRAM print exactly as samtools prints them:
// a scalar f with C's %g, a B:f array element with htslib's kputd. The
// values cover zeros of both signs, NaN and the infinities, denormals, the
// edges of kputd's own rounding range (1e-4 and 999999), values that round
// to a seventh digit, ties for its round-half-even step, and thousands of
// random float32s across every exponent.
func TestFloatTagsMatchSamtools(t *testing.T) {
	needSamtools(t)
	r := rand.New(rand.NewPCG(41, 42))
	vals := []string{"0", "-0", "nan", "inf", "-inf", "1e-45", "1.17549435e-38", "3.4028235e+38",
		"0.0001", "9.9999997e-05", "0.00010000001", "999999", "999999.5", "999999.4", "1000000",
		"0.5", "1.5", "2.5", "0.0099999998", "0.099999994", "123456.5", "12345.65", "0.1", "-7.22455",
		"1", "10", "100", "1e+06", "5e-05", "-0.00010001"}
	for range 3000 {
		f := float32(math.Ldexp(r.Float64()+0.5, r.IntN(260)-130))
		if r.IntN(2) == 0 {
			f = -f
		}
		vals = append(vals, strconv.FormatFloat(float64(f), 'g', -1, 32))
	}
	var b strings.Builder
	b.WriteString("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n")
	for i := 0; i < len(vals); i += 5 {
		arr := vals[i:min(i+5, len(vals))]
		fmt.Fprintf(&b, "f%05d\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tXF:f:%s\tXB:B:f,%s\n", i, vals[i], strings.Join(arr, ","))
	}
	dir := t.TempDir()
	sam := filepath.Join(dir, "f.sam")
	if err := os.WriteFile(sam, []byte(b.String()), 0o644); err != nil {
		t.Fatal(err)
	}
	ref, _ := filepath.Abs("cram/testdata/ref.fa")
	for _, f := range []struct{ name, flag string }{{"bam", "-b"}, {"cram", "-C"}} {
		out := filepath.Join(dir, "f."+f.name)
		samtools(t, "view", "--no-PG", f.flag, "-T", ref, "-o", out, sam)
		want := lines(samtools(t, "view", "-T", ref, out))
		rd, err := htsio.NewSamReader(out, htsio.NewSamReaderOpts().RefPath(ref))
		if err != nil {
			t.Fatal(err)
		}
		i := 0
		for rec, err := range rd.Records() {
			if err != nil {
				t.Fatal(err)
			}
			for _, tag := range []string{"XF", "XB"} {
				w := strings.Split(want[i], "\t")
				var wv string
				for _, fld := range w[11:] {
					if strings.HasPrefix(fld, tag+":") {
						wv = fld[5:]
					}
				}
				if got := rec.Tags[tag].Value; got != wv {
					t.Errorf("%s %s %s: cghts %q, samtools %q", f.name, rec.ReadName, tag, got, wv)
				}
			}
			i++
		}
		rd.Close()
		if i != len(want) {
			t.Fatalf("%s: %d records, samtools %d", f.name, i, len(want))
		}
	}
}
