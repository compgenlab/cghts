package vcf

import (
	"fmt"
	"io"
	"math/rand/v2"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"

	"github.com/compgenlab/cghts/internal/reftool"
)

// VCF reading, writing and region queries are checked here against bcftools,
// htslib's VCF implementation: the same file through cghts and through
// bcftools must give the same fields, the same records and the same query
// answers. A test of cghts against its own expectations cannot catch a
// misreading of the spec the code and the test share.

// refVcfHeader declares every kind of field VCF has: each INFO type, fixed
// and per-allele/per-genotype numbers, a flag, a character; FORMAT GT with
// AD (Number=R), PL (Number=G), a pair, a string; filters; symbolic alleles.
var refVcfHeader = []string{
	"##fileformat=VCFv4.2",
	"##FILTER=<ID=PASS,Description=\"All filters passed\">",
	"##FILTER=<ID=q10,Description=\"Quality below 10\">",
	"##FILTER=<ID=lowdp,Description=\"Depth below 5\">",
	"##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
	"##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">",
	"##INFO=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
	"##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP\">",
	"##INFO=<ID=NOTE,Number=1,Type=String,Description=\"A note\">",
	"##INFO=<ID=TAGS,Number=.,Type=String,Description=\"Tags\">",
	"##INFO=<ID=CH,Number=1,Type=Character,Description=\"A character\">",
	"##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">",
	"##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">",
	"##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"SV length\">",
	"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
	"##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
	"##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
	"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
	"##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred likelihoods\">",
	"##FORMAT=<ID=HQ,Number=2,Type=Integer,Description=\"Haplotype qualities\">",
	"##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Sample filter\">",
	"##ALT=<ID=DEL,Description=\"Deletion\">",
	"##ALT=<ID=NON_REF,Description=\"Any other allele\">",
	"##contig=<ID=chr1,length=2000000>",
	"##contig=<ID=chr2,length=500000>",
	"##contig=<ID=chrX,length=300000>",
	"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3",
}

var infoKeys = []string{"DP", "AF", "AD", "DB", "NOTE", "TAGS", "CH", "END", "SVTYPE", "SVLEN"}
var formatKeys = []string{"GT", "AD", "DP", "GQ", "PL", "HQ", "FT"}

// randomVcf writes n sorted records exercising the cases a parser can get
// wrong: multiallelic sites (Number=A/R/G lengths), missing values ("." and
// fields left off the end of a sample), flags, haploid and phased calls,
// missing genotypes, symbolic deletions with END and SVLEN, gVCF reference
// blocks, IDs with several entries, several filters and strings with spaces.
func randomVcf(t *testing.T, seed uint64, n int) string {
	t.Helper()
	r := rand.New(rand.NewPCG(seed, seed+1))
	contigs := []struct {
		name string
		len  int
	}{{"chr1", 2_000_000}, {"chr2", 500_000}, {"chrX", 300_000}}
	var b strings.Builder
	for _, l := range refVcfHeader {
		b.WriteString(l + "\n")
	}
	bases := "ACGT"
	for _, c := range contigs {
		pos := 0
		for i := 0; i < n/len(contigs); i++ {
			pos += 1 + r.IntN(2*c.len/n*len(contigs))
			if pos >= c.len-10000 {
				break
			}
			ref := string(bases[r.IntN(4)])
			var alts []string
			info := map[string]string{}
			kind := r.IntN(10)
			switch {
			case kind == 0: // symbolic deletion
				span := 50 + r.IntN(5000)
				alts = []string{"<DEL>"}
				info["SVTYPE"] = "DEL"
				info["END"] = strconv.Itoa(pos + span)
				info["SVLEN"] = strconv.Itoa(-span)
			case kind == 1: // gVCF reference block
				alts = []string{"<NON_REF>"}
				info["END"] = strconv.Itoa(pos + 1 + r.IntN(2000))
			case kind == 2: // deletion with explicit REF
				ref = ref + strings.Repeat(string(bases[r.IntN(4)]), 1+r.IntN(20))
				alts = []string{ref[:1]}
			default:
				for len(alts) < 1+r.IntN(3) {
					a := string(bases[r.IntN(4)])
					if r.IntN(5) == 0 {
						a += "TT"
					}
					if a != ref && !slices.Contains(alts, a) {
						alts = append(alts, a)
					}
				}
			}
			nalt := len(alts)
			if kind > 2 {
				info["AF"] = join(nalt, func(int) string { return fmt.Sprintf("%.3g", r.Float64()) }, r, 6)
				info["AD"] = join(nalt+1, func(int) string { return strconv.Itoa(r.IntN(50)) }, r, 6)
			}
			if r.IntN(3) > 0 {
				info["DP"] = strconv.Itoa(r.IntN(200))
			}
			if r.IntN(4) == 0 {
				info["DB"] = ""
			}
			if r.IntN(4) == 0 {
				info["NOTE"] = []string{"a note", "x", "with spaces in it", "."}[r.IntN(4)]
			}
			if r.IntN(5) == 0 {
				info["TAGS"] = strings.Join([]string{"t1", "t2", "t3"}[:1+r.IntN(3)], ",")
			}
			if r.IntN(6) == 0 {
				info["CH"] = string("xyz"[r.IntN(3)])
			}
			var infoCol []string
			for _, k := range infoKeys {
				if v, ok := info[k]; ok {
					if v == "" {
						infoCol = append(infoCol, k)
					} else {
						infoCol = append(infoCol, k+"="+v)
					}
				}
			}
			if len(infoCol) == 0 {
				infoCol = []string{"."}
			}
			id := "."
			switch r.IntN(4) {
			case 0:
				id = fmt.Sprintf("rs%d", r.IntN(1e7))
			case 1:
				id = fmt.Sprintf("rs%d;esv%d", r.IntN(1e7), r.IntN(1e5))
			}
			qual := []string{".", "30", "3.5", "1e+03", "99.25", "0"}[r.IntN(6)]
			filter := []string{"PASS", ".", "q10", "q10;lowdp"}[r.IntN(4)]

			ngt := (nalt + 1) * (nalt + 2) / 2
			var samples []string
			for s := 0; s < 3; s++ {
				var gt string
				switch r.IntN(8) {
				case 0:
					gt = "./."
				case 1:
					gt = "."
				case 2:
					gt = strconv.Itoa(r.IntN(nalt + 1)) // haploid
				case 3:
					gt = fmt.Sprintf("%d|%d", r.IntN(nalt+1), r.IntN(nalt+1))
				default:
					gt = fmt.Sprintf("%d/%d", r.IntN(nalt+1), r.IntN(nalt+1))
				}
				fields := []string{gt,
					join(nalt+1, func(int) string { return strconv.Itoa(r.IntN(40)) }, r, 8),
					maybe(r, strconv.Itoa(r.IntN(100))),
					maybe(r, strconv.Itoa(r.IntN(99))),
					join(ngt, func(int) string { return strconv.Itoa(r.IntN(300)) }, r, 8),
					fmt.Sprintf("%d,%d", r.IntN(60), r.IntN(60)),
					[]string{"PASS", "lowGQ", "."}[r.IntN(3)],
				}
				if r.IntN(4) == 0 { // trailing fields left off
					fields = fields[:1+r.IntN(len(fields)-1)]
				}
				samples = append(samples, strings.Join(fields, ":"))
			}
			fmt.Fprintf(&b, "%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", c.name, pos, id, ref,
				strings.Join(alts, ","), qual, filter, strings.Join(infoCol, ";"),
				strings.Join(formatKeys, ":"), strings.Join(samples, "\t"))
		}
	}
	path := filepath.Join(t.TempDir(), "in.vcf")
	if err := os.WriteFile(path, []byte(b.String()), 0o644); err != nil {
		t.Fatal(err)
	}
	return path
}

// join makes an n-valued list; now and then one value, or the whole list, is
// missing.
func join(n int, f func(int) string, r *rand.Rand, missingOneIn int) string {
	if r.IntN(missingOneIn*2) == 0 {
		return "."
	}
	vals := make([]string, n)
	for i := range vals {
		vals[i] = f(i)
		if r.IntN(missingOneIn*3) == 0 {
			vals[i] = "."
		}
	}
	return strings.Join(vals, ",")
}

func maybe(r *rand.Rand, v string) string {
	if r.IntN(6) == 0 {
		return "."
	}
	return v
}

func bcftools(t *testing.T, args ...string) string {
	t.Helper()
	cmd := exec.Command(reftool.Require(t, "bcftools"), args...)
	var stderr strings.Builder
	cmd.Stderr = &stderr
	out, err := cmd.Output()
	if err != nil {
		t.Fatalf("bcftools %s: %v\n%s", strings.Join(args, " "), err, stderr.String())
	}
	// htslib warns on stderr about input it had to fix up or guess at. A
	// warning on a file cghts wrote is a defect in that file.
	if w := strings.TrimSpace(stderr.String()); w != "" {
		t.Errorf("bcftools %s warned:\n%s", strings.Join(args, " "), w)
	}
	return string(out)
}

func vcfLines(s string) []string {
	s = strings.TrimRight(s, "\n")
	if s == "" {
		return nil
	}
	return strings.Split(s, "\n")
}

// queryFormat asks bcftools for every field the fixture has, each on its own:
// %INFO/X prints a value list or "." when absent (1/0 for a flag), and the
// bracketed part repeats per sample.
func queryFormat() string {
	f := "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER"
	for _, k := range infoKeys {
		f += "\t%INFO/" + k
	}
	f += "\t["
	for i, k := range formatKeys {
		if i > 0 {
			f += ":"
		}
		f += "%" + k
	}
	return f + "\t]\n"
}

// cghtsQuery renders a record the way queryFormat asks bcftools to, from
// cghts's parsed fields.
func cghtsQuery(t *testing.T, rec *VcfRecord) string {
	t.Helper()
	id := rec.ID()
	if id == "" {
		id = "." // cghts gives a missing ID as empty
	}
	cols := []string{rec.Chrom, strconv.Itoa(rec.Pos), id, rec.Ref, strings.Join(rec.Alt(), ",")}
	qual := strings.Split(rec.Line(), "\t")[5]
	if qual != "." {
		q, err := strconv.ParseFloat(qual, 32)
		if err != nil {
			t.Fatalf("QUAL %q: %v", qual, err)
		}
		// bcftools prints QUAL as htslib stores it: a float32, in %g.
		qual = strconv.FormatFloat(float64(float32(q)), 'g', -1, 32)
	}
	cols = append(cols, qual)
	// Filters is nil for PASS and empty, not nil, for "." (not filtered).
	switch f := rec.Filters(); {
	case f == nil:
		cols = append(cols, "PASS")
	case len(f) == 0:
		cols = append(cols, ".")
	default:
		cols = append(cols, strings.Join(f, ";"))
	}
	for _, k := range infoKeys {
		v, ok := rec.InfoValue(k)
		switch {
		case k == "DB" && ok: // a set flag prints 1; an absent one, like any absent field, "."
			cols = append(cols, "1")
		case !ok || v.IsMissing():
			cols = append(cols, ".")
		default:
			cols = append(cols, v.String())
		}
	}
	var samples strings.Builder
	for i := range rec.NumSamples() {
		s, err := rec.Sample(i)
		if err != nil {
			t.Fatal(err)
		}
		for j, k := range formatKeys {
			if j > 0 {
				samples.WriteByte(':')
			}
			v, ok := s.Get(k)
			if !ok || v.String() == "" {
				samples.WriteString(".")
			} else {
				samples.WriteString(v.String())
			}
		}
		samples.WriteByte('\t')
	}
	return strings.Join(cols, "\t") + "\t" + samples.String()
}

// Reading: every field of every record, as cghts parses it, is what bcftools
// reads from the same file.
func TestVcfReadMatchesBcftools(t *testing.T) {
	reftool.Require(t, "bcftools")
	for _, seed := range seeds(t) {
		in := randomVcf(t, seed, 600)
		want := vcfLines(bcftools(t, "query", "-f", queryFormat(), in))
		rd, err := NewVcfFile(in)
		if err != nil {
			t.Fatal(err)
		}
		var got []string
		for {
			rec, err := rd.NextRecord()
			if err == io.EOF || (err == nil && rec == nil) {
				break
			}
			if err != nil {
				t.Fatal(err)
			}
			got = append(got, cghtsQuery(t, rec))
		}
		rd.Close()
		if len(got) != len(want) {
			t.Fatalf("seed %d: cghts read %d records, bcftools %d", seed, len(got), len(want))
		}
		for i := range got {
			if got[i] != want[i] {
				t.Fatalf("seed %d, record %d:\n cghts    %s\n bcftools %s", seed, i, got[i], want[i])
			}
		}
	}
}

// Writing: what cghts writes -- unchanged, and after each kind of edit -- is
// a VCF bcftools reads without a warning, with exactly the records bcftools
// itself produces when asked to make the same edit.
func TestVcfWriteMatchesBcftools(t *testing.T) {
	reftool.Require(t, "bcftools")
	type edit struct {
		name   string
		header func(h *VcfHeader)
		record func(r *VcfRecord)
		bcf    []string // the same edit, done by bcftools
	}
	edits := []edit{
		{"unchanged", nil, nil, []string{"view"}},
		{"touched", nil, func(r *VcfRecord) { r.MarkDirty() }, []string{"view"}}, // rebuilt from the parsed model
		{"drop INFO/NOTE",
			func(h *VcfHeader) { h.RemoveInfo("NOTE") },
			func(r *VcfRecord) { r.Info().Remove("NOTE"); r.MarkDirty() },
			[]string{"annotate", "-x", "INFO/NOTE"}},
		{"drop FORMAT/HQ",
			func(h *VcfHeader) { h.RemoveFormat("HQ") },
			func(r *VcfRecord) {
				for i := range r.NumSamples() {
					s, _ := r.Sample(i)
					s.Remove("HQ")
				}
				r.SetFormatKeys(slices.DeleteFunc(slices.Clone(r.FormatKeys()), func(k string) bool { return k == "HQ" }))
			},
			[]string{"annotate", "-x", "FORMAT/HQ"}},
		{"clear ID", nil, func(r *VcfRecord) { r.ClearID() }, []string{"annotate", "-x", "ID"}},
		// ClearFilters returns a record to PASS, which is what bcftools does
		// when it resets filters and applies one nothing fails (annotate -x
		// FILTER instead leaves ".", "not filtered", a different claim).
		{"clear FILTER to PASS", nil, func(r *VcfRecord) { r.ClearFilters() }, []string{"filter", "-m", "x", "-s", "NEVER", "-e", "0"}},
		{"samples S3,S1",
			func(h *VcfHeader) { h.SetSamples([]string{"S3", "S1"}) },
			func(r *VcfRecord) { r.SubsetSamples([]int{2, 0}) },
			[]string{"view", "--no-update", "-s", "S3,S1"}},
	}
	for _, seed := range seeds(t) {
		in := randomVcf(t, seed, 400)
		for _, e := range edits {
			t.Run(fmt.Sprintf("%d/%s", seed, e.name), func(t *testing.T) {
				rd, err := NewVcfFile(in)
				if err != nil {
					t.Fatal(err)
				}
				defer rd.Close()
				h, err := rd.Header()
				if err != nil {
					t.Fatal(err)
				}
				if e.header != nil {
					e.header(h)
				}
				out := filepath.Join(t.TempDir(), "cghts.vcf")
				w, err := OpenVcfWriter(out)
				if err != nil {
					t.Fatal(err)
				}
				if err := w.WriteHeader(h); err != nil {
					t.Fatal(err)
				}
				for {
					rec, err := rd.NextRecord()
					if err == io.EOF || (err == nil && rec == nil) {
						break
					}
					if err != nil {
						t.Fatal(err)
					}
					if e.record != nil {
						e.record(rec)
					}
					if err := w.WriteRecord(rec); err != nil {
						t.Fatal(err)
					}
				}
				if err := w.Close(); err != nil {
					t.Fatal(err)
				}
				// Both sides through bcftools view, which normalizes formatting
				// the two may differ in harmlessly, and without headers, whose
				// bcftools_* provenance lines differ.
				got := vcfLines(bcftools(t, "view", "-H", out))
				refOut := filepath.Join(t.TempDir(), "bcftools.vcf")
				bcftools(t, append(append(e.bcf, "--no-version", "-o", refOut), in)...)
				want := vcfLines(bcftools(t, "view", "-H", refOut))
				if len(got) != len(want) {
					t.Fatalf("%d records, bcftools %d", len(got), len(want))
				}
				for i := range got {
					if got[i] != want[i] {
						t.Fatalf("record %d:\n cghts    %s\n bcftools %s", i, got[i], want[i])
					}
				}
				if e.name == "unchanged" {
					// Untouched records go out verbatim: byte-identical body.
					a, _ := os.ReadFile(in)
					b, _ := os.ReadFile(out)
					if body(string(a)) != body(string(b)) {
						t.Error("unchanged records were not written verbatim")
					}
				}
			})
		}
	}
}

func body(s string) string {
	var out []string
	for _, l := range strings.Split(s, "\n") {
		if !strings.HasPrefix(l, "#") {
			out = append(out, l)
		}
	}
	return strings.Join(out, "\n")
}

// Region queries on a bgzipped, tabix-indexed VCF return exactly the records
// bcftools view -r returns: records overlapping the region, the reference
// span of a symbolic deletion or gVCF block (INFO/END) included.
func TestVcfQueryMatchesBcftools(t *testing.T) {
	reftool.Require(t, "bcftools")
	for _, seed := range seeds(t) {
		dir := t.TempDir()
		gz := filepath.Join(dir, "in.vcf.gz")
		bcftools(t, "view", "--no-version", "-Oz", "-o", gz, randomVcf(t, seed, 3000))
		bcftools(t, "index", "-t", gz)
		rd, err := NewIndexedVcfReader(gz)
		if err != nil {
			t.Fatal(err)
		}
		r := rand.New(rand.NewPCG(seed, 99))
		type region struct {
			ref        string
			start, end int // 0-based half-open
		}
		var regions []region
		for _, c := range []struct {
			name string
			len  int
		}{{"chr1", 2_000_000}, {"chr2", 500_000}, {"chrX", 300_000}} {
			regions = append(regions, region{c.name, 0, c.len})
			n := 60
			if testing.Short() {
				n = 15
			}
			for range n {
				s := r.IntN(c.len)
				regions = append(regions, region{c.name, s, min(c.len, s+1+r.IntN(20000))})
			}
		}
		nonEmpty := 0
		for _, rg := range regions {
			want := vcfLines(bcftools(t, "view", "-H", "-r", fmt.Sprintf("%s:%d-%d", rg.ref, rg.start+1, rg.end), gz))
			if len(want) > 0 {
				nonEmpty++
			}
			it, err := rd.Query(rg.ref, rg.start, rg.end)
			if err != nil {
				t.Fatal(err)
			}
			var got []string
			for rec, err := range it {
				if err != nil {
					t.Fatal(err)
				}
				got = append(got, rec.Line())
			}
			if strings.Join(got, "\n") != strings.Join(want, "\n") {
				t.Fatalf("seed %d, %s:%d-%d: cghts %d records, bcftools %d\n got %q\nwant %q",
					seed, rg.ref, rg.start+1, rg.end, len(got), len(want), firstDiff(got, want), firstDiff(want, got))
			}
		}
		rd.Close()
		if nonEmpty < len(regions)/3 {
			t.Fatalf("only %d of %d regions returned records; the fixture is not exercising queries", nonEmpty, len(regions))
		}
	}
}

// firstDiff returns the lines of a that b lacks, at most three.
func firstDiff(a, b []string) []string {
	var out []string
	for _, l := range a {
		if !slices.Contains(b, l) {
			out = append(out, l)
			if len(out) == 3 {
				break
			}
		}
	}
	return out
}

// seeds is one fixed seed normally, and a sweep of them on pushes to main
// (CGHTS_SEED_SWEEP), so the randomized comparisons see more cases where it
// is cheap to wait for them.
func seeds(t *testing.T) []uint64 {
	if os.Getenv("CGHTS_SEED_SWEEP") != "" && !testing.Short() {
		return []uint64{1, 2, 3, 4, 5, 6, 7, 8}
	}
	return []uint64{1}
}

// Awkward but legal VCF: what parsers trip on rather than what generators
// write. Each record, read by cghts and written back rebuilt from its parsed
// fields (MarkDirty, so nothing is copied verbatim), must be the record
// bcftools reads. Undeclared fields are included on purpose: bcftools warns
// about them on the input, so its warnings are checked only on cghts's output.
func TestVcfEdgeCasesMatchBcftools(t *testing.T) {
	bin := reftool.Require(t, "bcftools")
	for _, tc := range []struct {
		name  string
		lines []string
	}{
		{"sites-only", []string{
			"##fileformat=VCFv4.2",
			"##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">",
			"##contig=<ID=1,length=1000>",
			"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
			"1\t10\t.\tA\tG\t.\t.\t.",
			"1\t11\trs1\tA\t*\t5\tPASS\tDP=3",
			"1\t12\t.\tAC\tA,ACC\t.\tPASS\tDP=0",
		}},
		{"breakends and symbolic", []string{
			"##fileformat=VCFv4.2",
			"##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">",
			"##INFO=<ID=MATEID,Number=.,Type=String,Description=\"m\">",
			"##ALT=<ID=INS,Description=\"i\">",
			"##contig=<ID=2,length=300000>",
			"##contig=<ID=13,length=200000>",
			"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
			"2\t321681\tbnd_W\tG\tG]13:123456]\t6\tPASS\tSVTYPE=BND;MATEID=bnd_Y",
			"2\t321682\tbnd_V\tT\t]13:123456]T\t6\tPASS\tSVTYPE=BND",
			"2\t321690\t.\tA\t<INS>\t.\t.\tSVTYPE=INS",
			"2\t321700\t.\tA\tA[13:1[,C\t.\t.\t.",
		}},
		{"undeclared and encoded", []string{
			"##fileformat=VCFv4.3",
			"##INFO=<ID=NOTE,Number=1,Type=String,Description=\"n\">",
			"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">",
			"##contig=<ID=chr1,length=5000>",
			"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB",
			"chr1\t1\t.\tA\tC\t10\tundeclared\tNOTE=a%3Db%3Bc%25d;XX=1;FLAGX\tGT:YY\t0/1:7\t.",
			"chr1\t2\t.\tA\tC\t10\tPASS\tNOTE=x\tGT\t.\t1/1",
			"chr1\t3\t.\tA\tC,G\t.\t.\t.\tGT:YY\t./.:.\t2|1",
		}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dir := t.TempDir()
			in := filepath.Join(dir, "in.vcf")
			os.WriteFile(in, []byte(strings.Join(tc.lines, "\n")+"\n"), 0o644)
			ref, err := exec.Command(bin, "view", "-H", in).Output() // warnings on the input are expected
			if err != nil {
				t.Fatal(err)
			}
			want := vcfLines(string(ref))

			rd, err := NewVcfFile(in)
			if err != nil {
				t.Fatal(err)
			}
			defer rd.Close()
			h, err := rd.Header()
			if err != nil {
				t.Fatal(err)
			}
			out := filepath.Join(dir, "cghts.vcf")
			w, _ := OpenVcfWriter(out)
			w.WriteHeader(h)
			for {
				rec, err := rd.NextRecord()
				if err == io.EOF || (err == nil && rec == nil) {
					break
				}
				if err != nil {
					t.Fatal(err)
				}
				rec.MarkDirty()
				if err := w.WriteRecord(rec); err != nil {
					t.Fatal(err)
				}
			}
			if err := w.Close(); err != nil {
				t.Fatal(err)
			}
			got, err := exec.Command(bin, "view", "-H", out).Output()
			if err != nil {
				t.Fatalf("bcftools cannot read the cghts output: %v", err)
			}
			if g := vcfLines(string(got)); strings.Join(g, "\n") != strings.Join(want, "\n") {
				t.Errorf("rebuilt records differ from bcftools' reading:\n got %q\nwant %q", g, want)
			}
		})
	}
}
