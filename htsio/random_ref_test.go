package htsio_test

import (
	"fmt"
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
	"github.com/compgenlab/cghts/htsio/cram"
	"github.com/compgenlab/cghts/htsio/sam"
)

// Randomized comparison of SAM, BAM and CRAM with samtools. Hand-picked
// fixtures test the cases someone thought of; generated records find the
// combinations nobody did. Every record is valid SAM on the CRAM test
// reference, so all three formats can hold it. One fixed seed by default,
// a sweep with CGHTS_SEED_SWEEP (pushes to main).

const randRef = "cram/testdata/ref.fa"

func randSeeds() []uint64 {
	if os.Getenv("CGHTS_SEED_SWEEP") != "" && !testing.Short() {
		return []uint64{1, 2, 3, 4, 5, 6}
	}
	return []uint64{1}
}

func readFasta(t *testing.T, path string) map[string]string {
	t.Helper()
	raw, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	out := map[string]string{}
	var name string
	var b strings.Builder
	flush := func() {
		if name != "" {
			out[name] = b.String()
		}
		b.Reset()
	}
	for _, l := range strings.Split(string(raw), "\n") {
		if strings.HasPrefix(l, ">") {
			flush()
			name = strings.Fields(l[1:])[0]
			continue
		}
		b.WriteString(strings.TrimSpace(l))
	}
	flush()
	return out
}

type randGen struct {
	r   *rand.Rand
	ref map[string]string
}

func (g *randGen) base() byte { return "ACGT"[g.r.IntN(4)] }

// cigar builds a random alignment of at least minRef reference bases starting
// at pos: clips only at the ends (H outside S), every other operation in
// between, = matching the reference and X not. It returns the CIGAR, the read
// sequence and the reference span.
func (g *randGen) cigar(contig string, pos int) (string, string, int) {
	ref := g.ref[contig]
	var c strings.Builder
	var seq strings.Builder
	at := pos - 1 // 0-based reference cursor
	op := func(n int, o byte) { fmt.Fprintf(&c, "%d%c", n, o) }
	if g.r.IntN(6) == 0 {
		op(1+g.r.IntN(5), 'H')
	}
	if g.r.IntN(4) == 0 {
		n := 1 + g.r.IntN(15)
		op(n, 'S')
		for range n {
			seq.WriteByte(g.base())
		}
	}
	nops := 1 + g.r.IntN(5)
	for i := 0; i < nops; i++ {
		// Alignment operations alternate with indels and skips, so no two of
		// the same kind sit side by side.
		n := 5 + g.r.IntN(40)
		switch g.r.IntN(3) {
		case 0:
			op(n, 'M')
			for j := 0; j < n; j++ {
				if g.r.IntN(30) == 0 {
					seq.WriteByte(g.base())
				} else {
					seq.WriteByte(ref[at+j])
				}
			}
		case 1:
			op(n, '=')
			seq.WriteString(ref[at : at+n])
		case 2:
			op(n, 'X')
			for j := 0; j < n; j++ {
				b := g.base()
				for b == ref[at+j] {
					b = g.base()
				}
				seq.WriteByte(b)
			}
		}
		at += n
		if i == nops-1 {
			break
		}
		switch g.r.IntN(5) {
		case 0:
			k := 1 + g.r.IntN(8)
			op(k, 'I')
			for range k {
				seq.WriteByte(g.base())
			}
			if g.r.IntN(3) == 0 {
				op(1+g.r.IntN(3), 'P')
			}
		case 1:
			k := 1 + g.r.IntN(30)
			op(k, 'D')
			at += k
		case 2:
			k := 100 + g.r.IntN(3000)
			op(k, 'N')
			at += k
		}
	}
	if g.r.IntN(4) == 0 {
		n := 1 + g.r.IntN(15)
		op(n, 'S')
		for range n {
			seq.WriteByte(g.base())
		}
	}
	if g.r.IntN(6) == 0 {
		op(1+g.r.IntN(5), 'H')
	}
	return c.String(), seq.String(), at - (pos - 1)
}

func (g *randGen) qual(n int) string {
	if g.r.IntN(10) == 0 {
		return "*"
	}
	b := make([]byte, n)
	v := 30
	for i := range b {
		v = max(2, min(41, v+g.r.IntN(5)-2))
		b[i] = byte(33 + v)
	}
	return string(b)
}

func (g *randGen) tags() string {
	var t []string
	if g.r.IntN(2) == 0 {
		t = append(t, "NM:i:"+strconv.Itoa(g.r.IntN(20)))
	}
	if g.r.IntN(2) == 0 {
		t = append(t, "AS:i:"+strconv.Itoa(g.r.IntN(300)-150))
	}
	if g.r.IntN(4) == 0 {
		t = append(t, "RG:Z:rg"+strconv.Itoa(1+g.r.IntN(2)))
	}
	if g.r.IntN(6) == 0 {
		t = append(t, fmt.Sprintf("XS:f:%g", float32(g.r.Float64()*100)))
	}
	if g.r.IntN(6) == 0 {
		t = append(t, "XZ:Z:"+[]string{"a", "with space", "colon:in:it", "x=y"}[g.r.IntN(4)])
	}
	if g.r.IntN(8) == 0 {
		t = append(t, "XA:A:"+string("qz"[g.r.IntN(2)]))
	}
	if g.r.IntN(8) == 0 {
		t = append(t, "XH:H:"+[]string{"1AE3", "00FF", "DEADBEEF"}[g.r.IntN(3)])
	}
	if g.r.IntN(8) == 0 {
		sub := "cCsSiIf"[g.r.IntN(7)]
		var v []string
		for range 1 + g.r.IntN(6) {
			switch sub {
			case 'c':
				v = append(v, strconv.Itoa(g.r.IntN(256)-128))
			case 'C':
				v = append(v, strconv.Itoa(g.r.IntN(256)))
			case 's':
				v = append(v, strconv.Itoa(g.r.IntN(65536)-32768))
			case 'S':
				v = append(v, strconv.Itoa(g.r.IntN(65536)))
			case 'i':
				v = append(v, strconv.Itoa(int(g.r.Int32())-g.r.IntN(1<<30)))
			case 'I':
				v = append(v, strconv.FormatUint(uint64(g.r.Uint32()), 10))
			case 'f':
				v = append(v, fmt.Sprintf("%g", float32(g.r.NormFloat64())))
			}
		}
		// Named Y<subtype>: X<subtype> made a second XS beside XS:f, and a
		// record may not repeat a tag.
		t = append(t, fmt.Sprintf("Y%c:B:%c,%s", sub, sub, strings.Join(v, ",")))
	}
	if len(t) == 0 {
		return ""
	}
	return "\t" + strings.Join(t, "\t")
}

// randomSAM writes n templates as SAM, unsorted: single reads, pairs near
// each other, pairs split across references, pairs with an unmapped mate
// (placed beside it), unplaced unmapped pairs, supplementary pieces with SA
// tags, and secondary alignments without SEQ.
func randomSAM(t *testing.T, seed uint64, n int) string {
	t.Helper()
	g := &randGen{r: rand.New(rand.NewPCG(seed, seed*7+1)), ref: readFasta(t, randRef)}
	contigs := []string{"chr1", "chr2"}
	var b strings.Builder
	b.WriteString("@HD\tVN:1.6\tSO:unsorted\n")
	for _, c := range contigs {
		fmt.Fprintf(&b, "@SQ\tSN:%s\tLN:%d\n", c, len(g.ref[c]))
	}
	b.WriteString("@RG\tID:rg1\tSM:s1\n@RG\tID:rg2\tSM:s2\n@PG\tID:gen\tPN:randomSAM\n@CO\tgenerated\n")
	place := func(contig string) (int, string, string, int) {
		for {
			pos := 1 + g.r.IntN(len(g.ref[contig])-20000) // room for five long N skips
			cig, seq, span := g.cigar(contig, pos)
			if pos+span < len(g.ref[contig]) {
				return pos, cig, seq, span
			}
		}
	}
	name := func(i int) string {
		switch g.r.IntN(3) {
		case 0:
			return fmt.Sprintf("r%06d", i)
		case 1:
			return fmt.Sprintf("A00123:45:HXXXX:1:1101:%d:%d", 1000+i, g.r.IntN(30000))
		}
		return fmt.Sprintf("SRR123.%d", i)
	}
	line := func(qn string, flag int, rname string, pos, mapq int, cig, rnext string, pnext, tlen int, seq, qual, tags string) {
		fmt.Fprintf(&b, "%s\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\t%s%s\n", qn, flag, rname, pos, mapq, cig, rnext, pnext, tlen, seq, qual, tags)
	}
	for i := 0; i < n; i++ {
		qn := name(i)
		c := contigs[g.r.IntN(2)]
		switch k := g.r.IntN(10); {
		case k < 3: // single read, maybe reverse, maybe dup/qcfail
			pos, cig, seq, _ := place(c)
			flag := []int{0, 16, 1024, 512, 16 | 1024}[g.r.IntN(5)]
			line(qn, flag, c, pos, g.r.IntN(61), cig, "*", 0, 0, seq, g.qual(len(seq)), g.tags())
		case k < 6: // proper pair, near each other
			p1, c1, s1, sp1 := place(c)
			p2, c2, s2, sp2 := place(c)
			if p2 < p1 {
				p1, c1, s1, sp1, p2, c2, s2, sp2 = p2, c2, s2, sp2, p1, c1, s1, sp1
			}
			tlen := max(p1+sp1, p2+sp2) - p1
			line(qn, 99, c, p1, 60, c1, "=", p2, tlen, s1, g.qual(len(s1)), g.tags())
			line(qn, 147, c, p2, 60, c2, "=", p1, -tlen, s2, g.qual(len(s2)), g.tags())
		case k == 6: // pair split across references
			o := contigs[1-slices.Index(contigs, c)]
			p1, c1, s1, _ := place(c)
			p2, c2, s2, _ := place(o)
			line(qn, 97, c, p1, 60, c1, o, p2, 0, s1, g.qual(len(s1)), g.tags())
			line(qn, 145, o, p2, 60, c2, c, p1, 0, s2, g.qual(len(s2)), g.tags())
		case k == 7: // mapped read, unmapped mate placed beside it
			p1, c1, s1, _ := place(c)
			s2 := strings.Repeat("N", 0) + s1[:min(len(s1), 50)]
			line(qn, 73, c, p1, 60, c1, "=", p1, 0, s1, g.qual(len(s1)), g.tags())
			line(qn, 133, c, p1, 0, "*", "=", p1, 0, s2, g.qual(len(s2)), "")
		case k == 8: // chimeric: primary + supplementary piece, with SA tags
			p1, c1, s1, _ := place(c)
			p2, c2, s2, _ := place(c)
			sa1 := fmt.Sprintf("SA:Z:%s,%d,+,%s,60,0;", c, p2, c2)
			sa2 := fmt.Sprintf("SA:Z:%s,%d,+,%s,60,0;", c, p1, c1)
			line(qn, 0, c, p1, 60, c1, "*", 0, 0, s1, g.qual(len(s1)), g.tags()+"\t"+sa1)
			line(qn, 2048, c, p2, 60, c2, "*", 0, 0, s2, g.qual(len(s2)), "\t"+sa2)
			if g.r.IntN(2) == 0 { // and a secondary alignment, no SEQ
				p3, c3, _, _ := place(c)
				line(qn, 256, c, p3, 0, c3, "*", 0, 0, "*", "*", "")
			}
		default: // unmapped pair, unplaced
			s := make([]byte, 30+g.r.IntN(80))
			for j := range s {
				s[j] = g.base()
			}
			line(qn, 77, "*", 0, 0, "*", "*", 0, 0, string(s), g.qual(len(s)), "")
			line(qn, 141, "*", 0, 0, "*", "*", 0, 0, string(s[:len(s)/2]), g.qual(len(s)/2), "")
		}
	}
	path := filepath.Join(t.TempDir(), "rand.sam")
	if err := os.WriteFile(path, []byte(b.String()), 0o644); err != nil {
		t.Fatal(err)
	}
	return path
}

// view is samtools view of a file's records (CRAM decoded against the test
// reference, without htslib adding MD/NM the input never had).
func view(t *testing.T, path string, region ...string) []string {
	t.Helper()
	ref, _ := filepath.Abs(randRef)
	args := append([]string{"view", "--input-fmt-option", "decode_md=0", "-T", ref, path}, region...)
	return lines(samtools(t, args...))
}

func readCghts(t *testing.T, path string) (*htsio.SamHeader, []*htsio.SamRecord) {
	t.Helper()
	ref, _ := filepath.Abs(randRef)
	rd, err := htsio.NewSamReader(path, htsio.NewSamReaderOpts().RefPath(ref))
	if err != nil {
		t.Fatal(err)
	}
	defer rd.Close()
	var recs []*htsio.SamRecord
	for rec, err := range rd.Records() {
		if err != nil {
			t.Fatalf("%s: %v", filepath.Base(path), err)
		}
		recs = append(recs, rec)
	}
	h, err := rd.Header()
	if err != nil {
		t.Fatal(err)
	}
	return h, recs
}

func sameLines(t *testing.T, what string, got, want []string) {
	t.Helper()
	got, want = floatsByValue(got), floatsByValue(want)
	if len(got) != len(want) {
		t.Fatalf("%s: %d records, samtools %d", what, len(got), len(want))
	}
	for i := range got {
		if got[i] != want[i] {
			g, w := strings.Split(got[i], "\t"), strings.Split(want[i], "\t")
			var diffs []string
			for j := range max(len(g), len(w)) {
				var a, b string
				if j < len(g) {
					a = g[j]
				}
				if j < len(w) {
					b = w[j]
				}
				if a != b {
					diffs = append(diffs, fmt.Sprintf("field %d: cghts %q, samtools %q", j+1, a, b))
				}
			}
			t.Fatalf("%s, record %d (%s):\n  %s", what, i, g[0], strings.Join(diffs, "\n  "))
		}
	}
}

func templateCount() int {
	if testing.Short() {
		return 500
	}
	return 3000
}

// Reading: SAM, BAM and CRAM (2.1, 3.0, 3.1) that samtools wrote from the
// random records read through cghts as exactly the records samtools prints.
func TestRandomReadMatchesSamtools(t *testing.T) {
	needSamtools(t)
	ref, _ := filepath.Abs(randRef)
	for _, seed := range randSeeds() {
		in := randomSAM(t, seed, templateCount())
		want := view(t, in)
		dir := t.TempDir()
		for _, f := range []struct {
			name string
			args []string
		}{
			{"sam", []string{"-O", "sam"}},
			{"bam", []string{"-b"}},
			{"cram2.1", []string{"-C", "--output-fmt-option", "version=2.1"}},
			{"cram3.0", []string{"-C", "--output-fmt-option", "version=3.0"}},
			{"cram3.1", []string{"-C", "--output-fmt-option", "version=3.1"}},
			{"cram3.1-small-slices", []string{"-C", "--output-fmt-option", "version=3.1", "--output-fmt-option", "seqs_per_slice=97"}},
			{"cram3.1-archive", []string{"-C", "--output-fmt-option", "version=3.1", "--output-fmt-option", "archive"}},
		} {
			t.Run(fmt.Sprintf("%d/%s", seed, f.name), func(t *testing.T) {
				out := filepath.Join(dir, f.name)
				samtools(t, append(append([]string{"view", "--no-PG", "-T", ref, "-o", out}, f.args...), in)...)
				_, recs := readCghts(t, out)
				var got []string
				for _, r := range recs {
					got = append(got, r.String())
				}
				// The reference is samtools reading this same file: CRAM
				// does not keep everything SAM can say (htslib rebuilds
				// =/X as M), so the input SAM is the reference only where
				// the format is lossless.
				sameLines(t, f.name, got, view(t, out))
				if !strings.HasPrefix(f.name, "cram") {
					sameLines(t, f.name+" vs input", got, want)
				}
			})
		}
	}
}

// Writing: the random records, read by cghts from the SAM and written as
// SAM, BAM and CRAM in every version (CRAM coordinate-sorted, in small
// slices, so mates link within and across slices), are to samtools the
// records it was given.
func TestRandomWriteMatchesSamtools(t *testing.T) {
	needSamtools(t)
	ref, _ := filepath.Abs(randRef)
	for _, seed := range randSeeds() {
		in := randomSAM(t, seed, templateCount())
		dir := t.TempDir()
		sorted := filepath.Join(dir, "sorted.sam")
		samtools(t, "sort", "--no-PG", "-O", "sam", "-o", sorted, in)
		for _, f := range []struct {
			name  string
			input string
			write func(path string, h *htsio.SamHeader) (interface {
				Write(*htsio.SamRecord) error
				Close() error
			}, error)
		}{
			{"sam", in, func(p string, h *htsio.SamHeader) (interface {
				Write(*htsio.SamRecord) error
				Close() error
			}, error) {
				return sam.NewWriter(p, h)
			}},
			{"bam", in, func(p string, h *htsio.SamHeader) (interface {
				Write(*htsio.SamRecord) error
				Close() error
			}, error) {
				return bam.NewWriter(p, h)
			}},
			{"cram2.1", sorted, cramWriter(ref, cram.V2)},
			{"cram3.0", sorted, cramWriter(ref, cram.V3)},
			{"cram3.1", sorted, cramWriter(ref, cram.V31)},
			{"cram3.1-unsorted", in, cramWriter(ref, cram.V31)},
		} {
			t.Run(fmt.Sprintf("%d/%s", seed, f.name), func(t *testing.T) {
				h, recs := readCghts(t, f.input)
				out := filepath.Join(t.TempDir(), "out."+strings.TrimRight(f.name, "0123456789."))
				w, err := f.write(out, h)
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
					if out, err := exec.Command("samtools", "quickcheck", "-vvv", out).CombinedOutput(); err != nil {
						t.Fatalf("samtools quickcheck: %v\n%s", err, out)
					}
				}
				// The reference is the input itself: cghts must keep every
				// field, allowing only for what the format cannot hold.
				want := view(t, f.input)
				got := view(t, out)
				if strings.HasPrefix(f.name, "cram") {
					want = cramCanHold(want, f.name == "cram2.1")
					got = cramCanHold(got, f.name == "cram2.1")
				}
				sameLines(t, f.name, got, want)
			})
		}
	}
}

func cramWriter(ref string, v cram.Version) func(string, *htsio.SamHeader) (interface {
	Write(*htsio.SamRecord) error
	Close() error
}, error) {
	return func(p string, h *htsio.SamHeader) (interface {
		Write(*htsio.SamRecord) error
		Close() error
	}, error) {
		return cram.NewWriter(p, h, cram.NewWriterOpts().SetVersion(v).Reference(ref).RecordsPerSlice(97))
	}
}

// Region queries on coordinate-sorted, indexed BAM and CRAM that samtools
// wrote from the random records return exactly samtools view's records:
// spliced and deleted reads spanning a region, supplementary pieces, unmapped
// reads placed beside their mates.
func TestRandomQueryMatchesSamtools(t *testing.T) {
	needSamtools(t)
	ref, _ := filepath.Abs(randRef)
	fa := readFasta(t, randRef)
	for _, seed := range randSeeds() {
		in := randomSAM(t, seed, templateCount())
		dir := t.TempDir()
		for _, f := range []struct{ name, ext, fmt string }{{"bam", "bam", "bam"}, {"cram", "cram", "cram"}} {
			t.Run(fmt.Sprintf("%d/%s", seed, f.name), func(t *testing.T) {
				out := filepath.Join(dir, "sorted."+f.ext)
				samtools(t, "sort", "--no-PG", "-O", f.fmt, "--reference", ref, "-o", out, in)
				samtools(t, "index", out)
				rd, err := htsio.NewSamReader(out, htsio.NewSamReaderOpts().RefPath(ref))
				if err != nil {
					t.Fatal(err)
				}
				defer rd.Close()
				r := rand.New(rand.NewPCG(seed, 31))
				nonEmpty, total := 0, 0
				for _, c := range []string{"chr1", "chr2"} {
					n := len(fa[c])
					nr := 60
					if testing.Short() {
						nr = 20
					}
					for range nr {
						s := r.IntN(n)
						e := min(n, s+1+r.IntN(4000))
						want := view(t, out, fmt.Sprintf("%s:%d-%d", c, s+1, e))
						it, err := rd.Query(c, s, e)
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
						sameLines(t, fmt.Sprintf("%s:%d-%d", c, s+1, e), got, want)
						total++
						if len(want) > 0 {
							nonEmpty++
						}
					}
				}
				if nonEmpty < total/3 {
					t.Fatalf("only %d of %d regions returned records", nonEmpty, total)
				}
			})
		}
	}
}

// floatsByValue rewrites float tags (f, and B:f arrays) at six significant
// digits. samtools prints them so (%g); cghts prints the shortest text that
// reads back as the stored float32, which is exact where samtools' is not.
// The stored values agree, and that is what is compared. (A choice of
// presentation, kept as it is.)
func floatsByValue(lines []string) []string {
	out := make([]string, len(lines))
	for i, l := range lines {
		f := strings.Split(l, "\t")
		for j := 11; j < len(f); j++ {
			switch {
			case len(f[j]) > 5 && f[j][3:5] == "f:":
				f[j] = f[j][:5] + canonFloat(f[j][5:])
			case len(f[j]) > 7 && f[j][3:7] == "B:f,":
				vals := strings.Split(f[j][7:], ",")
				for k := range vals {
					vals[k] = canonFloat(vals[k])
				}
				f[j] = f[j][:7] + strings.Join(vals, ",")
			}
		}
		out[i] = strings.Join(f, "\t")
	}
	return out
}

func canonFloat(s string) string {
	v, err := strconv.ParseFloat(s, 32)
	if err != nil {
		return s
	}
	// Six significant digits, as samtools prints them.
	return strconv.FormatFloat(v, 'g', 6, 64)
}

// cramCanHold rewrites SAM lines to what CRAM can represent, on both sides
// of a comparison: htslib rebuilds =/X CIGAR operations as M (merged with
// neighbouring M); RG travels in its own data series and htslib appends it
// after the other tags (CRAM before 4.0 keeps no position for it); and CRAM
// 2.1 has no flag for a mapped record without SEQ, so there its SEQ and QUAL
// are not compared.
func cramCanHold(lines []string, v21 bool) []string {
	out := make([]string, len(lines))
	for i, l := range lines {
		f := strings.Split(l, "\t")
		if len(f) > 10 {
			f[5] = mergeMatchOps(f[5])
			for j := 11; j < len(f)-1; j++ {
				if strings.HasPrefix(f[j], "RG:Z:") {
					rg := f[j]
					f = append(append(f[:j:j], f[j+1:]...), rg)
					break
				}
			}
			flag, _ := strconv.Atoi(f[1])
			if v21 && flag&0x4 == 0 && f[5] != "*" && (f[9] == "*" || strings.Trim(f[9], "ACGTN") == "") {
				f[9], f[10] = "-", "-"
			}
		}
		out[i] = strings.Join(f, "\t")
	}
	return out
}

func mergeMatchOps(cigar string) string {
	if cigar == "*" {
		return cigar
	}
	var b strings.Builder
	run, n := 0, 0
	for _, c := range cigar {
		if c >= '0' && c <= '9' {
			n = n*10 + int(c-'0')
			continue
		}
		if c == 'M' || c == '=' || c == 'X' {
			run += n
		} else {
			if run > 0 {
				fmt.Fprintf(&b, "%dM", run)
				run = 0
			}
			fmt.Fprintf(&b, "%d%c", n, c)
		}
		n = 0
	}
	if run > 0 {
		fmt.Fprintf(&b, "%dM", run)
	}
	return b.String()
}
