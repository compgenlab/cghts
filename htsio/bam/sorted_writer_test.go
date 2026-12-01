package bam

import (
	"fmt"
	"math/rand/v2"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/compgenlab/cghts/htsio"
)

func sortHeader() *htsio.SamHeader {
	h := htsio.NewSamHeader()
	h.AddLine("@HD\tVN:1.6")
	h.AddLine("@SQ\tSN:chr2\tLN:100000")
	h.AddLine("@SQ\tSN:chr1\tLN:100000") // header order, not name order, decides
	return h
}

// sortInput is a shuffled set of records with every tie the sorter has to
// order: equal positions, equal names, both mates of a pair, unmapped reads,
// and tags of every kind (the BAM writer re-derives integer widths).
func sortInput(n int) []*htsio.SamRecord {
	r := rand.New(rand.NewPCG(5, 6))
	var recs []*htsio.SamRecord
	for i := range n {
		ref, pos := []string{"chr1", "chr2", "*"}[r.IntN(3)], 1+r.IntN(50)
		cigar := "4M"
		flag := []int{65, 129, 0, 4, 16, 81, 145}[r.IntN(7)]
		if ref == "*" {
			// Valid SAM: no reference means unmapped (htslib adds 0x4 itself).
			pos, cigar, flag = 0, "*", flag|0x4
		}
		rec := &htsio.SamRecord{
			ReadName: fmt.Sprintf("q%02d", r.IntN(n/3+1)),
			Flag:     flag,
			RefName:  ref, Pos: pos, MapQ: 60, Cigar: cigar,
			RefNext: "*", Seq: "ACGT", Qual: "IIII",
		}
		rec.SetTag("XI", htsio.SamTag{Type: 'i', Value: fmt.Sprint(i)}) // input position
		rec.SetTag("XZ", htsio.SamTag{Type: 'Z', Value: "a b:c"})
		rec.SetTag("XB", htsio.SamTag{Type: 'B', Value: "s,-1,300"})
		rec.SetTag("XF", htsio.SamTag{Type: 'f', Value: "0.5"})
		recs = append(recs, rec)
	}
	return recs
}

// sortedLines writes recs through a sorted writer that spills every maxMem
// bytes, and returns the output as SAM lines.
func sortedLines(t *testing.T, recs []*htsio.SamRecord, coord bool, maxMem int) []string {
	t.Helper()
	dir := t.TempDir()
	out := filepath.Join(dir, "out.bam")
	w, err := NewSortedWriter(out, sortHeader(), coord)
	if err != nil {
		t.Fatal(err)
	}
	w.maxMem = maxMem
	for _, rec := range recs {
		if err := w.Write(rec); err != nil {
			t.Fatal(err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	if left, _ := os.ReadDir(dir); len(left) != 1 {
		t.Errorf("temp files left behind beside the output: %v", left)
	}
	fh, err := os.Open(out)
	if err != nil {
		t.Fatal(err)
	}
	rd, err := NewReader(fh, out, nil)
	if err != nil {
		t.Fatal(err)
	}
	defer rd.Close()
	var lines []string
	for rec, err := range rd.Records() {
		if err != nil {
			t.Fatal(err)
		}
		lines = append(lines, rec.String())
	}
	return lines
}

func field(line string, i int) string { return strings.Split(line, "\t")[i] }

func inputPos(line string) int {
	var n int
	for _, f := range strings.Split(line, "\t")[11:] {
		if strings.HasPrefix(f, "XI:i:") {
			fmt.Sscan(f[5:], &n)
		}
	}
	return n
}

// Records come out in order -- header order of references, unmapped last,
// then position; or name, then flag -- with ties in input order, and the
// result is the same whether everything fits in memory or spills.
func TestSortedWriterOrder(t *testing.T) {
	recs := sortInput(300)
	refRank := map[string]int{"chr2": 0, "chr1": 1, "*": 2}
	for _, coord := range []bool{true, false} {
		want := sortedLines(t, recs, coord, 1<<30)
		for i := 1; i < len(want); i++ {
			a, b := want[i-1], want[i]
			var c int
			if coord {
				c = refRank[field(a, 2)] - refRank[field(b, 2)]
				if c == 0 {
					c = atoi(field(a, 3)) - atoi(field(b, 3))
				}
				if c == 0 {
					c = atoi(field(a, 1))&0x10 - atoi(field(b, 1))&0x10
				}
			} else {
				c = strings.Compare(field(a, 0), field(b, 0))
				if c == 0 {
					c = atoi(field(a, 1))&0xC0 - atoi(field(b, 1))&0xC0
				}
			}
			if c > 0 || (c == 0 && inputPos(a) > inputPos(b)) {
				t.Fatalf("coord=%v: out of order at %d:\n%s\n%s", coord, i, a, b)
			}
		}
		for _, mem := range []int{2000, 300} {
			if got := sortedLines(t, recs, coord, mem); !slices.Equal(got, want) {
				t.Errorf("coord=%v: spilling every %d bytes changed the output", coord, mem)
			}
		}
	}
}

// Tags survive the temp files exactly: types, B arrays, spaces and colons in
// strings, and their order.
func TestSortedWriterKeepsTags(t *testing.T) {
	recs := sortInput(30)
	byPos := map[int]string{}
	for i, r := range recs {
		byPos[i] = strings.Join(strings.Split(r.String(), "\t")[11:], "\t")
	}
	for _, line := range sortedLines(t, recs, true, 300) {
		if got := strings.Join(strings.Split(line, "\t")[11:], "\t"); got != byPos[inputPos(line)] {
			t.Errorf("tags changed:\n got %s\nwant %s", got, byPos[inputPos(line)])
		}
	}
}

// The output is exactly samtools sort's (coordinate) and samtools sort -N's
// (name, byte order), line for line, ties included: samtools keeps ties in
// input order, as this writer does. Run in memory and spilled.
func TestSortedWriterMatchesSamtools(t *testing.T) {
	if _, err := exec.LookPath("samtools"); err != nil {
		t.Skip("samtools not available")
	}
	recs := sortInput(400)
	var body strings.Builder
	for _, l := range sortHeader().Lines {
		body.WriteString(l + "\n")
	}
	for _, r := range recs {
		body.WriteString(r.String() + "\n")
	}
	sam := filepath.Join(t.TempDir(), "in.sam")
	if err := os.WriteFile(sam, []byte(body.String()), 0o644); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		coord bool
		args  []string
	}{
		{true, []string{"sort", "-O", "SAM", sam}},
		{false, []string{"sort", "-N", "-O", "SAM", sam}},
	} {
		out, err := exec.Command("samtools", tc.args...).Output()
		if err != nil {
			t.Fatalf("samtools %v: %v", tc.args, err)
		}
		var want []string
		for _, l := range strings.Split(strings.TrimSpace(string(out)), "\n") {
			if !strings.HasPrefix(l, "@") {
				want = append(want, l)
			}
		}
		for _, mem := range []int{1 << 30, 500} {
			got := sortedLines(t, recs, tc.coord, mem)
			if len(got) != len(want) {
				t.Fatalf("coord=%v mem=%d: %d records, samtools %d", tc.coord, mem, len(got), len(want))
			}
			for i := range got {
				if got[i] != want[i] {
					t.Errorf("coord=%v mem=%d: record %d differs from samtools:\n got %s\nwant %s", tc.coord, mem, i, got[i], want[i])
					break
				}
			}
		}
	}
}

func atoi(s string) int {
	var n int
	fmt.Sscan(s, &n)
	return n
}
