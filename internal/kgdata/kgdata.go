// Package kgdata provides the 1000 Genomes test fixture: real reads of sample
// HG00096 (GBR, GRCh38 low coverage, bwa-mem) from a window of chr20, moved
// onto their own contig with that slice of the reference, so the SAM/BAM/CRAM
// tests can run real data through every format.
//
// The data is not in the repository. It is fetched on first use -- the reads
// with samtools from the 1000 Genomes site, the reference slice from EBI's
// reference server -- built into a local cache, and checked against recorded
// SHA-256 sums, so a change upstream fails loudly instead of quietly testing
// other data. Tests use it only when CGHTS_REAL_DATA is set; CI sets it on
// pushes to main and on tags, and caches the directory between runs.
//
// The cache is CGHTS_TESTDATA_DIR, or cghts-testdata under the user cache
// directory. Delete it to rebuild.
package kgdata

import (
	"bufio"
	"crypto/sha256"
	"encoding/hex"
	"fmt"
	"io"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/compgenlab/cghts/internal/reftool"
)

const (
	// Version names the cache directory; bump it when the fixture changes.
	Version = "1000g-HG00096-chr20w-v1"

	// Contig is the window's contig in the fixture, and Length its length.
	Contig = "chr20w"
	Length = windowEnd - windowStart + 1

	cramURL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/data/GBR/HG00096/alignment/HG00096.alt_bwamem_GRCh38DH.20150718.GBR.low_coverage.cram"
	// GRCh38 chr20, by its MD5 on EBI's reference server.
	chr20MD5  = "b18e6c531b0bd70e949a7fc20859cb01"
	refgetURL = "https://www.ebi.ac.uk/ena/cram/md5/"

	queryRegion = "chr20:30000001-30300000"
	windowStart = 29990001 // 1-based, inclusive: reads wholly inside are kept
	windowEnd   = 30310000

	// SHA-256 of what the build produces; see Get.
	refSliceSHA = "4b1efdfcc0b2dad8ca364f709f52ca6b681bb309bb84cecaa88a76e66f2fb8ea"
	samSHA      = "3605b8b45c9b3c82ad2e87c0640c7e6f1fa7bac1c503a29ba7718e1b3f2d8aa7"
)

// Fixture is a built fixture: a coordinate-sorted, indexed BAM and the
// reference slice (FASTA with .fai) it aligns to.
type Fixture struct {
	BAM, Ref string
}

var (
	once     sync.Once
	fixture  Fixture
	buildErr error
)

// Get returns the fixture, building it into the cache on first use. It skips
// the test unless CGHTS_REAL_DATA is set: real-data tests run on pushes to
// main and on tags, not on pull requests.
func Get(t testing.TB) Fixture {
	t.Helper()
	if os.Getenv("CGHTS_REAL_DATA") == "" {
		t.Skip("real-data tests run on pushes to main and on tags; set CGHTS_REAL_DATA=1 to run them (the 1000 Genomes data is fetched once and cached)")
	}
	reftool.Require(t, "samtools")
	once.Do(func() { fixture, buildErr = build() })
	if buildErr != nil {
		t.Fatalf("1000 Genomes fixture: %v", buildErr)
	}
	return fixture
}

func cacheDir() (string, error) {
	if d := os.Getenv("CGHTS_TESTDATA_DIR"); d != "" {
		return d, nil
	}
	d, err := os.UserCacheDir()
	if err != nil {
		return "", err
	}
	return filepath.Join(d, "cghts-testdata"), nil
}

func build() (Fixture, error) {
	root, err := cacheDir()
	if err != nil {
		return Fixture{}, err
	}
	dir := filepath.Join(root, Version)
	f := Fixture{BAM: filepath.Join(dir, "HG00096.chr20w.bam"), Ref: filepath.Join(dir, "chr20w.fa")}
	if ok, _ := checksumsMatch(dir); ok {
		return f, nil
	}

	// Build into a fresh directory and rename it into place, so concurrent
	// test binaries (go test runs packages in parallel) never see half a
	// fixture, and a failed build leaves nothing behind.
	if err := os.MkdirAll(root, 0o755); err != nil {
		return Fixture{}, err
	}
	tmp, err := os.MkdirTemp(root, Version+".tmp-")
	if err != nil {
		return Fixture{}, err
	}
	defer os.RemoveAll(tmp)

	slice, err := fetchRefSlice()
	if err != nil {
		return Fixture{}, fmt.Errorf("reference slice: %w", err)
	}
	if sum := sha(slice); sum != refSliceSHA {
		return Fixture{}, fmt.Errorf("reference slice sha256 %s, want %s: EBI's chr20 is not what the fixture was built from", sum, refSliceSHA)
	}
	if err := writeFasta(filepath.Join(tmp, "chr20w.fa"), slice); err != nil {
		return Fixture{}, err
	}

	// samtools decodes the remote CRAM against the whole of chr20, which it
	// fetches from EBI by MD5; REF_CACHE keeps that 64 MB copy across builds.
	region, err := samtoolsRegion(filepath.Join(root, "refcache"))
	if err != nil {
		return Fixture{}, fmt.Errorf("reads: %w", err)
	}
	sam := transform(region)
	if sum := sha([]byte(sam)); sum != samSHA {
		return Fixture{}, fmt.Errorf("fixture SAM sha256 %s, want %s: the 1000 Genomes data, or samtools' rendering of it, changed", sum, samSHA)
	}
	samPath := filepath.Join(tmp, "fixture.sam")
	if err := os.WriteFile(samPath, []byte(sam), 0o644); err != nil {
		return Fixture{}, err
	}
	for _, args := range [][]string{
		{"faidx", filepath.Join(tmp, "chr20w.fa")},
		{"sort", "--no-PG", "-o", filepath.Join(tmp, "HG00096.chr20w.bam"), samPath},
		{"index", filepath.Join(tmp, "HG00096.chr20w.bam")},
	} {
		if out, err := exec.Command("samtools", args...).CombinedOutput(); err != nil {
			return Fixture{}, fmt.Errorf("samtools %s: %v\n%s", args[0], err, out)
		}
	}
	os.RemoveAll(dir)
	if err := os.Rename(tmp, dir); err != nil {
		// Another test binary finished first; use its copy if it is sound.
		if ok, _ := checksumsMatch(dir); ok {
			return f, nil
		}
		return Fixture{}, err
	}
	// The whole of chr20 was needed only to decode the remote CRAM; the
	// fixture carries its own slice. Dropping it keeps the cache at ~6 MB.
	os.RemoveAll(filepath.Join(root, "refcache"))
	return f, nil
}

// checksumsMatch reports whether dir holds a complete fixture: the recorded
// sums of the inputs, plus the BAM and index samtools built from them.
func checksumsMatch(dir string) (bool, error) {
	for _, p := range []string{"HG00096.chr20w.bam", "HG00096.chr20w.bam.bai", "chr20w.fa.fai"} {
		if _, err := os.Stat(filepath.Join(dir, p)); err != nil {
			return false, err
		}
	}
	fa, err := os.ReadFile(filepath.Join(dir, "chr20w.fa"))
	if err != nil {
		return false, err
	}
	var seq strings.Builder
	for _, l := range strings.Split(string(fa), "\n")[1:] {
		seq.WriteString(l)
	}
	if sha([]byte(seq.String())) != refSliceSHA {
		return false, nil
	}
	sam, err := os.ReadFile(filepath.Join(dir, "fixture.sam"))
	if err != nil {
		return false, err
	}
	return sha(sam) == samSHA, nil
}

// fetchRefSlice fetches the window of chr20 by an HTTP range request: EBI's
// reference server serves a sequence as plain bases, so the window's bytes
// are exactly the slice.
func fetchRefSlice() ([]byte, error) {
	req, err := http.NewRequest("GET", refgetURL+chr20MD5, nil)
	if err != nil {
		return nil, err
	}
	req.Header.Set("Range", fmt.Sprintf("bytes=%d-%d", windowStart-1, windowEnd-1))
	c := &http.Client{Timeout: 5 * time.Minute}
	resp, err := c.Do(req)
	if err != nil {
		return nil, err
	}
	defer resp.Body.Close()
	if resp.StatusCode != http.StatusPartialContent {
		return nil, fmt.Errorf("%s: HTTP %s (wanted 206 for a range request)", req.URL, resp.Status)
	}
	b, err := io.ReadAll(resp.Body)
	if err != nil {
		return nil, err
	}
	if len(b) != Length {
		return nil, fmt.Errorf("got %d bases, want %d", len(b), Length)
	}
	return b, nil
}

func writeFasta(path string, seq []byte) error {
	var b strings.Builder
	fmt.Fprintf(&b, ">%s GRCh38 chr20:%d-%d\n", Contig, windowStart, windowEnd)
	for i := 0; i < len(seq); i += 60 {
		b.Write(seq[i:min(i+60, len(seq))])
		b.WriteByte('\n')
	}
	return os.WriteFile(path, []byte(b.String()), 0o644)
}

func samtoolsRegion(refCache string) (string, error) {
	cmd := exec.Command("samtools", "view", "-h", "--no-PG", cramURL, queryRegion)
	cmd.Env = append(os.Environ(),
		"REF_PATH="+refgetURL+"%s",
		"REF_CACHE="+filepath.Join(refCache, "%2s", "%2s", "%s"))
	var stderr strings.Builder
	cmd.Stderr = &stderr
	cmd.Dir = os.TempDir() // samtools may drop the remote index beside cwd
	out, err := cmd.Output()
	if err != nil {
		return "", fmt.Errorf("samtools view %s %s: %v\n%s", cramURL, queryRegion, err, stderr.String())
	}
	return string(out), nil
}

var cigarRef = regexp.MustCompile(`(\d+)([MDN=X])`)

// transform keeps every read wholly inside the window and moves it onto
// Contig, changing nothing else: POS shifts; a mate inside the window moves
// with it (RNEXT "=", PNEXT shifted), one outside keeps its real chr20
// position; @SQ lines lose UR and M5, so no tool fetches references, and
// gain Contig; a @CO line says where the data came from.
func transform(region string) string {
	var hdr []string
	var recs [][]string
	sc := bufio.NewScanner(strings.NewReader(region))
	sc.Buffer(make([]byte, 0, 1<<20), 1<<26)
	for sc.Scan() {
		l := sc.Text()
		if strings.HasPrefix(l, "@") {
			hdr = append(hdr, l)
			continue
		}
		recs = append(recs, strings.Split(l, "\t"))
	}
	refSpan := func(cig string) int {
		n := 0
		for _, m := range cigarRef.FindAllStringSubmatch(cig, -1) {
			v, _ := strconv.Atoi(m[1])
			n += v
		}
		return n
	}
	var keep [][]string
	for _, f := range recs {
		pos, _ := strconv.Atoi(f[3])
		span := 1
		if f[5] != "*" {
			span = max(refSpan(f[5]), 1)
		}
		if f[2] == "chr20" && pos >= windowStart && pos+span-1 <= windowEnd {
			keep = append(keep, f)
		}
	}
	type mateKey struct {
		name string
		mate int
	}
	present := map[mateKey]bool{}
	for _, f := range keep {
		fl, _ := strconv.Atoi(f[1])
		present[mateKey{f[0], fl & 0xC0}] = true
	}
	var out []string
	for _, f := range keep {
		fl, _ := strconv.Atoi(f[1])
		pos, _ := strconv.Atoi(f[3])
		f[2] = Contig
		f[3] = strconv.Itoa(pos - windowStart + 1)
		mate := 0x40
		if fl&0x40 != 0 {
			mate = 0x80
		}
		if f[6] == "=" || f[6] == "chr20" {
			pn, _ := strconv.Atoi(f[7])
			if pn >= windowStart && pn <= windowEnd && present[mateKey{f[0], mate}] {
				f[6], f[7] = "=", strconv.Itoa(pn-windowStart+1)
			} else {
				f[6] = "chr20"
			}
		}
		out = append(out, strings.Join(f, "\t"))
	}
	var nh []string
	lastSQ := -1
	for _, h := range hdr {
		if strings.HasPrefix(h, "@SQ") {
			var kept []string
			for _, x := range strings.Split(h, "\t") {
				if !strings.HasPrefix(x, "UR:") && !strings.HasPrefix(x, "M5:") {
					kept = append(kept, x)
				}
			}
			h = strings.Join(kept, "\t")
			lastSQ = len(nh)
		}
		nh = append(nh, h)
	}
	sq := fmt.Sprintf("@SQ\tSN:%s\tLN:%d\tAS:GRCh38-chr20:%d-%d", Contig, Length, windowStart, windowEnd)
	nh = append(nh[:lastSQ+1], append([]string{sq}, nh[lastSQ+1:]...)...)
	nh = append(nh, fmt.Sprintf("@CO\tcghts test fixture: 1000 Genomes HG00096 (GBR), GRCh38 low coverage, chr20:%d-%d moved to contig %s (internal/kgdata)", windowStart, windowEnd, Contig))
	return strings.Join(append(nh, out...), "\n") + "\n"
}

func sha(b []byte) string {
	s := sha256.Sum256(b)
	return hex.EncodeToString(s[:])
}
