package extsort

import (
	"bufio"
	"cmp"
	"fmt"
	"math/rand/v2"
	"os"
	"slices"
	"strconv"
	"strings"
	"testing"
)

// rec is a test record: a key and its position in the input.
type rec struct {
	key     string
	arrival int
}

func compareRec(a, b rec) int {
	if c := strings.Compare(a.key, b.key); c != 0 {
		return c
	}
	return cmp.Compare(a.arrival, b.arrival)
}

var recCodec = Codec[rec]{
	Encode: func(w *bufio.Writer, r rec) {
		w.WriteString(strconv.Itoa(r.arrival))
		w.WriteByte('\t')
		w.WriteString(r.key)
	},
	Decode: func(line string) (rec, error) {
		a, k, ok := strings.Cut(line, "\t")
		n, err := strconv.Atoi(a)
		if !ok || err != nil {
			return rec{}, fmt.Errorf("bad line %q", line)
		}
		return rec{key: k, arrival: n}, nil
	},
	Size: func(r rec) int { return len(r.key) + 32 },
}

func sortAll(t *testing.T, in []rec, memLimit int, dir string) ([]rec, int) {
	t.Helper()
	s := New(compareRec, recCodec, memLimit, dir)
	for _, r := range in {
		if err := s.Add(r); err != nil {
			t.Fatal(err)
		}
	}
	runs := s.Runs()
	var out []rec
	if err := s.Each(func(r rec) error { out = append(out, r); return nil }); err != nil {
		t.Fatal(err)
	}
	return out, runs
}

// The same records come out in the same order whether they are sorted in
// memory, spilled to many runs, or merged in several levels.
func TestSorterOrderDoesNotDependOnSpilling(t *testing.T) {
	r := rand.New(rand.NewPCG(1, 2))
	var in []rec
	for i := range 5000 {
		// Few distinct keys, so ties are broken by arrival throughout.
		in = append(in, rec{key: fmt.Sprintf("k%03d", r.IntN(300)), arrival: i})
	}
	want := slices.Clone(in)
	slices.SortFunc(want, compareRec)

	defer func(n int) { FanIn = n }(FanIn)
	for _, tc := range []struct {
		name     string
		memLimit int
		fanIn    int
		minRuns  int
	}{
		{"in memory", 1 << 30, 64, 0},
		{"one level", 4000, 64, 20},
		{"many levels", 400, 3, 300},
	} {
		FanIn = tc.fanIn
		dir := t.TempDir()
		got, runs := sortAll(t, in, tc.memLimit, dir)
		if runs < tc.minRuns {
			t.Errorf("%s: %d runs, want at least %d", tc.name, runs, tc.minRuns)
		}
		if !slices.Equal(got, want) {
			t.Errorf("%s: order differs from an in-memory sort", tc.name)
		}
		if left, _ := os.ReadDir(dir); len(left) != 0 {
			t.Errorf("%s: run files left behind: %v", tc.name, left)
		}
	}
}

// More runs than FanIn: only the excess is merged first, so 100 runs at
// FanIn 64 take one intermediate merge of 37 runs (101 files in all), not a
// rewrite of every run. Each record goes in its own run here.
func TestSorterMergesOnlyTheExcess(t *testing.T) {
	defer func(n int) { FanIn = n }(FanIn)
	FanIn = 64
	var in []rec
	for i := range 100 {
		in = append(in, rec{key: fmt.Sprintf("k%03d", (i*37)%100), arrival: i})
	}
	s := New(compareRec, recCodec, 1, t.TempDir())
	for _, r := range in {
		if err := s.Add(r); err != nil {
			t.Fatal(err)
		}
	}
	if s.Runs() != 100 {
		t.Fatalf("want 100 runs before the merge, got %d", s.Runs())
	}
	var got []rec
	if err := s.Each(func(r rec) error { got = append(got, r); return nil }); err != nil {
		t.Fatal(err)
	}
	if s.Runs() != 101 {
		t.Errorf("%d run files written; want 101 (one intermediate merge)", s.Runs())
	}
	want := slices.Clone(in)
	slices.SortFunc(want, compareRec)
	if !slices.Equal(got, want) {
		t.Error("order differs from an in-memory sort")
	}

	// 64 runs or fewer: no intermediate merge at all.
	s = New(compareRec, recCodec, 1, t.TempDir())
	for _, r := range in[:64] {
		s.Add(r)
	}
	s.Each(func(rec) error { return nil })
	if s.Runs() != 64 {
		t.Errorf("64 runs: %d files written, want 64", s.Runs())
	}
}

// Runs are gzip-compressed and hold long lines intact.
func TestSorterRunsAreCompressed(t *testing.T) {
	dir := t.TempDir()
	long := strings.Repeat("ACGT", 100_000)
	s := New(compareRec, recCodec, 1, dir) // every record its own run
	for i, k := range []string{long, "b", long + "A"} {
		if err := s.Add(rec{key: k, arrival: i}); err != nil {
			t.Fatal(err)
		}
	}
	files, err := os.ReadDir(s.dir)
	if err != nil || len(files) != 3 {
		t.Fatalf("want 3 run files, got %v (%v)", files, err)
	}
	for _, e := range files {
		b, err := os.ReadFile(s.dir + "/" + e.Name())
		if err != nil {
			t.Fatal(err)
		}
		if len(b) < 2 || b[0] != 0x1f || b[1] != 0x8b {
			t.Errorf("%s is not gzip", e.Name())
		}
		if len(b) > 100_000 {
			t.Errorf("%s is %d bytes for 400 kb of repetitive text; not compressed", e.Name(), len(b))
		}
	}
	var got []string
	if err := s.Each(func(r rec) error { got = append(got, r.key); return nil }); err != nil {
		t.Fatal(err)
	}
	if want := []string{long, long + "A", "b"}; !slices.Equal(got, want) {
		t.Errorf("long keys did not survive the runs (%d records)", len(got))
	}
}

func TestParseSize(t *testing.T) {
	for in, want := range map[string]int{"768M": 768 << 20, "2g": 2 << 30, "64K": 64 << 10, "100": 100, "1mb": 1 << 20} {
		if got, err := ParseSize(in); err != nil || got != want {
			t.Errorf("ParseSize(%q) = %d, %v; want %d", in, got, err, want)
		}
	}
	for _, in := range []string{"", "lots", "0", "-1M", "1T"} {
		if _, err := ParseSize(in); err == nil {
			t.Errorf("ParseSize(%q) accepted", in)
		}
	}
}
