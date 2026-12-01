package htsio_test

import (
	"os"
	"path/filepath"
	"testing"

	"github.com/compgenlab/cghts/htsio/cram"
)

func TestZZBlock(t *testing.T) {
	ref, _ := filepath.Abs(randRef)
	in := randomSAM(t, 1, 3000)
	out := filepath.Join(t.TempDir(), "x.cram")
	samtools(t, "view", "--no-PG", "-T", ref, "-C", "--output-fmt-option", "version=3.1", "-o", out, in)
	cram.DebugBlock = func(m byte, d []byte) {
		os.WriteFile("/tmp/claude-0/-home-user-cgkit/33e1f8bc-99c6-5c29-be89-f21b98d43426/scratchpad/bad.r4x16", d, 0o644)
		t.Logf("method %d, %d bytes, flags %02x", m, len(d), d[0])
	}
	readCghts(t, out)
}
