package gtf

import (
	"fmt"
	"io"
	"math/rand"
	"slices"
	"sort"
	"strings"
	"testing"
)

func structuresOf(t *testing.T, text string, tags ...string) *Structures {
	t.Helper()
	s, err := LoadStructures(strings.NewReader(text), tags)
	if err != nil {
		t.Fatalf("LoadStructures: %v", err)
	}
	return s
}

// Every gene and transcript is the model's: identity, backfilled attributes,
// extent, and each transcript's exons merged.
func TestStructuresMatchTheModel(t *testing.T) {
	for _, tags := range [][]string{nil, {"basic"}} {
		model := loadTestGTF(t, tags...)
		got := map[string]*GeneStructure{}
		for _, g := range structuresOf(t, testGTF, tags...).Genes {
			got[g.Ref+"\t"+g.ID] = g
		}
		if len(got) != len(model.Genes()) {
			t.Errorf("tags %v: %d genes, model %d", tags, len(got), len(model.Genes()))
		}
		for _, mg := range model.Genes() {
			g := got[mg.Ref+"\t"+mg.GeneID]
			if g == nil {
				t.Errorf("tags %v: gene %s missing", tags, mg.GeneID)
				continue
			}
			if g.Name != mg.GeneName || g.Type != mg.BioType || g.Status != mg.Status ||
				g.Strand != mg.Strand || g.Start != mg.Start || g.End != mg.End {
				t.Errorf("tags %v: gene %+v, model %+v", tags, *g, *mg)
			}
			if len(g.Transcripts) != len(mg.Transcripts) {
				t.Errorf("tags %v: %s has %d transcripts, model %d", tags, mg.GeneID, len(g.Transcripts), len(mg.Transcripts))
			}
			for _, tx := range g.Transcripts {
				mt := mg.Transcripts[tx.ID]
				if mt == nil {
					t.Errorf("tags %v: transcript %s not in the model", tags, tx.ID)
					continue
				}
				var want []Interval
				for _, e := range mt.Exons {
					want = append(want, Interval{e.Start, e.End})
				}
				if want = MergeIntervals(want); !slices.Equal(tx.Exons, want) {
					t.Errorf("tags %v: %s exons %v, model %v", tags, tx.ID, tx.Exons, want)
				}
			}
		}
	}
}

// A GTF of overlapping genes, with gene rows, in GENCODE's gene-grouped order.
func overlappingGenesGTF(r *rand.Rand, nGenes int) []string {
	var lines []string
	start := 1000
	for gi := 0; gi < nGenes; gi++ {
		gid := fmt.Sprintf("G%d", gi)
		strand := []string{"+", "-"}[r.Intn(2)]
		var txLines []string
		gs, ge := 1<<30, 0
		for ti := 0; ti < 1+r.Intn(3); ti++ {
			s := start + r.Intn(300)
			for ei := 0; ei < 1+r.Intn(4); ei++ {
				e := s + 50 + r.Intn(200)
				txLines = append(txLines, fmt.Sprintf("chr1\tt\texon\t%d\t%d\t.\t%s\t.\tgene_id \"%s\"; transcript_id \"%s.%d\";", s+1, e, strand, gid, gid, ti))
				gs, ge = min(gs, s), max(ge, e)
				s = e + 100 + r.Intn(400)
			}
		}
		lines = append(lines, fmt.Sprintf("chr1\tt\tgene\t%d\t%d\t.\t%s\t.\tgene_id \"%s\";", gs+1, ge, strand, gid))
		lines = append(lines, txLines...)
		start += 200 + r.Intn(1500) // genes overlap often
	}
	return lines
}

// positionSorted sorts rows by start, as a GTF prepared for tabix is, which
// interleaves overlapping genes' rows. A gene row sorts before its exons.
func positionSorted(lines []string) []string {
	out := slices.Clone(lines)
	start := func(l string) int {
		var s int
		fmt.Sscanf(strings.Split(l, "\t")[3], "%d", &s)
		return s
	}
	sort.SliceStable(out, func(i, j int) bool {
		si, sj := start(out[i]), start(out[j])
		if si != sj {
			return si < sj
		}
		return strings.Contains(out[i], "\tgene\t") && !strings.Contains(out[j], "\tgene\t")
	})
	return out
}

// countingReader records how far into the input the scan had read.
type countingReader struct {
	r io.Reader
	n int
}

func (c *countingReader) Read(p []byte) (int, error) {
	n, err := c.r.Read(p)
	c.n += n
	return n, err
}

// Gene-grouped and position-sorted copies of one file give the same genes,
// each in its own file's first-seen order, and the scan emits genes before it
// has read the whole file.
func TestScanGeneStructuresStreamsEitherOrder(t *testing.T) {
	for seed := int64(1); seed <= 20; seed++ {
		r := rand.New(rand.NewSource(seed))
		grouped := overlappingGenesGTF(r, 400)
		want := structuresOf(t, strings.Join(grouped, "\n")+"\n")
		for name, lines := range map[string][]string{"grouped": grouped, "sorted": positionSorted(grouped)} {
			text := strings.Join(lines, "\n") + "\n"
			cr := &countingReader{r: strings.NewReader(text)}
			var got []*GeneStructure
			earliest := -1
			err := ScanGeneStructures(cr, nil, func(g *GeneStructure) error {
				if earliest < 0 {
					earliest = cr.n
				}
				got = append(got, g)
				return nil
			})
			if err != nil {
				t.Fatalf("seed %d %s: %v", seed, name, err)
			}
			if len(got) != len(want.Genes) {
				t.Fatalf("seed %d %s: %d genes, want %d", seed, name, len(got), len(want.Genes))
			}
			var firstSeen []string
			for _, l := range lines {
				id := strings.Split(strings.SplitN(l, "gene_id \"", 2)[1], "\"")[0]
				if !slices.Contains(firstSeen, id) {
					firstSeen = append(firstSeen, id)
				}
			}
			byID := map[string]*GeneStructure{}
			for _, w := range want.Genes {
				byID[w.ID] = w
			}
			for i := range got {
				if got[i].ID != firstSeen[i] {
					t.Fatalf("seed %d %s: gene %d is %s, but %s was seen first", seed, name, i, got[i].ID, firstSeen[i])
				}
				g, w := got[i], byID[got[i].ID]
				if g.ID != w.ID || g.Start != w.Start || g.End != w.End || len(g.Transcripts) != len(w.Transcripts) {
					t.Fatalf("seed %d %s: gene %d %+v, want %+v", seed, name, i, *g, *w)
				}
				for _, wt := range w.Transcripts {
					k := slices.IndexFunc(g.Transcripts, func(x *TranscriptStructure) bool { return x.ID == wt.ID })
					if k < 0 || !slices.Equal(g.Transcripts[k].Exons, wt.Exons) {
						t.Fatalf("seed %d %s: transcript %s differs", seed, name, wt.ID)
					}
				}
			}
			if earliest >= len(text)/2 {
				t.Errorf("seed %d %s: first gene emitted after reading %d of %d bytes; the scan is not streaming", seed, name, earliest, len(text))
			}
		}
	}
}

// Without gene rows the extent is unknown until the chromosome ends.
func TestScanGeneStructuresWithoutGeneRows(t *testing.T) {
	text := "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"A\"; transcript_id \"A1\";\n" +
		"chr1\tt\texon\t1001\t1100\t.\t+\t.\tgene_id \"B\"; transcript_id \"B1\";\n" +
		"chr1\tt\texon\t5001\t5100\t.\t+\t.\tgene_id \"A\"; transcript_id \"A2\";\n" + // A again, far on
		"chr2\tt\texon\t101\t200\t.\t+\t.\tgene_id \"C\"; transcript_id \"C1\";\n"
	s := structuresOf(t, text)
	if len(s.Genes) != 3 || s.Genes[0].ID != "A" || len(s.Genes[0].Transcripts) != 2 || s.Genes[0].End != 5100 {
		t.Errorf("genes %+v", s.Genes)
	}
}

// A gene's rows reappearing after it was emitted is an error, never a second
// partial gene.
func TestScanGeneStructuresRefusesAGeneThatReturns(t *testing.T) {
	for name, text := range map[string]string{
		"chromosome not together": "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"A\"; transcript_id \"A1\";\n" +
			"chr2\tt\texon\t101\t200\t.\t+\t.\tgene_id \"C\"; transcript_id \"C1\";\n" +
			"chr1\tt\texon\t301\t400\t.\t+\t.\tgene_id \"A\"; transcript_id \"A1\";\n",
		"exon outside the gene row": "chr1\tt\tgene\t101\t200\t.\t+\t.\tgene_id \"A\";\n" +
			"chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"A\"; transcript_id \"A1\";\n" +
			"chr1\tt\tgene\t301\t400\t.\t+\t.\tgene_id \"B\";\n" +
			"chr1\tt\texon\t351\t380\t.\t+\t.\tgene_id \"A\"; transcript_id \"A1\";\n",
	} {
		err := ScanGeneStructures(strings.NewReader(text), nil, func(*GeneStructure) error { return nil })
		if err == nil || !strings.Contains(err.Error(), "gene A") {
			t.Errorf("%s: err = %v, want one naming gene A", name, err)
		}
	}
}

func TestFitsCases(t *testing.T) {
	spliced := &TranscriptStructure{Exons: []Interval{{100, 200}, {300, 400}, {500, 600}}}
	retained := &TranscriptStructure{Exons: []Interval{{100, 400}, {500, 600}}}
	for _, tc := range []struct {
		name          string
		segs          []Interval
		spl, retained bool
	}{
		{"within the first exon", []Interval{{150, 190}}, true, true},
		{"into the first intron", []Interval{{190, 210}}, false, true},
		{"spliced at the first intron", []Interval{{190, 200}, {300, 310}}, true, false},
		{"skips the second exon", []Interval{{190, 200}, {500, 510}}, false, false},
		{"junction shifted by one", []Interval{{190, 199}, {300, 310}}, false, false},
		{"spliced at the second intron", []Interval{{390, 400}, {500, 510}}, true, true},
		{"before the transcript", []Interval{{80, 120}}, false, false},
		{"no segments", nil, false, false},
	} {
		if got := spliced.Fits(tc.segs); got != tc.spl {
			t.Errorf("%s: spliced fits %v, want %v", tc.name, got, tc.spl)
		}
		if got := retained.Fits(tc.segs); got != tc.retained {
			t.Errorf("%s: retained fits %v, want %v", tc.name, got, tc.retained)
		}
	}
}

// Fits is the definition: over the read's own span, the bases it covers are
// exactly the transcript's exonic bases.
func TestFitsMatchesTheDefinition(t *testing.T) {
	r := rand.New(rand.NewSource(1))
	for i := 0; i < 20000; i++ {
		var exons []Interval
		s := r.Intn(50)
		for n := 1 + r.Intn(4); n > 0; n-- {
			e := s + 1 + r.Intn(30)
			exons = append(exons, Interval{s, e})
			s = e + r.Intn(30) // zero-length introns too
		}
		tx := &TranscriptStructure{Exons: MergeIntervals(exons)}
		var segs []Interval
		p := r.Intn(60)
		for n := 1 + r.Intn(3); n > 0; n-- {
			e := p + 1 + r.Intn(25)
			segs = append(segs, Interval{p, e})
			p = e + 1 + r.Intn(40)
		}
		covered := map[int]bool{}
		for _, sg := range segs {
			for b := sg.Start; b < sg.End; b++ {
				covered[b] = true
			}
		}
		want := true
		for b := segs[0].Start; b < segs[len(segs)-1].End; b++ {
			exonic := false
			for _, e := range tx.Exons {
				exonic = exonic || (e.Start <= b && b < e.End)
			}
			if exonic != covered[b] {
				want = false
			}
		}
		if got := tx.Fits(segs); got != want {
			t.Fatalf("exons %v segments %v: Fits %v, definition %v", tx.Exons, segs, got, want)
		}
	}
}
