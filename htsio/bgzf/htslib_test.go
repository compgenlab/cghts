package bgzf

import (
	"bytes"
	"fmt"
	"io"
	"math/rand/v2"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strconv"
	"testing"
)

// BGZF is checked here against htslib's bgzip, the reference: what cghts
// writes, bgzip must test clean and decompress to the input; what bgzip
// writes, cghts must read back exactly, concatenated streams included; and a
// .gzi index must list the same blocks, and seek to the same bytes, as
// htslib's. The tests skip without bgzip on PATH; CI installs it.

func needBgzip(t *testing.T) string {
	t.Helper()
	p, err := exec.LookPath("bgzip")
	if err != nil {
		t.Skip("htslib bgzip not on PATH; it is the reference these tests compare against")
	}
	return p
}

func run(t *testing.T, name string, args ...string) []byte {
	t.Helper()
	out, err := exec.Command(name, args...).Output()
	if err != nil {
		msg := ""
		if ee, ok := err.(*exec.ExitError); ok {
			msg = string(ee.Stderr)
		}
		t.Fatalf("%s %v: %v\n%s", name, args, err, msg)
	}
	return out
}

// payloads covers an empty file, a short one, a block boundary, a long
// compressible text and incompressible bytes (which make the largest blocks).
func payloads() map[string][]byte {
	r := rand.New(rand.NewPCG(11, 12))
	var text bytes.Buffer
	for i := 0; text.Len() < 1_500_000; i++ {
		fmt.Fprintf(&text, "chr%d\t%d\t%d\tfeature_%x\n", 1+i%22, i*37, i*37+r.IntN(500), r.Uint64())
	}
	random := make([]byte, 400_000)
	for i := range random {
		random[i] = byte(r.Uint32())
	}
	return map[string][]byte{
		"empty":   nil,
		"short":   []byte("hello\n"),
		"onebloc": bytes.Repeat([]byte("A"), 65280),
		"text":    text.Bytes(),
		"random":  random,
	}
}

// What cghts writes -- single-threaded, parallel, at any level, in small
// writes -- bgzip tests clean and decompresses to the input.
func TestBgzipReadsOurOutput(t *testing.T) {
	bin := needBgzip(t)
	writers := map[string]func(w io.Writer) (*Writer, error){
		"default":  func(w io.Writer) (*Writer, error) { return NewWriter(w), nil },
		"parallel": func(w io.Writer) (*Writer, error) { return NewParallelWriter(w, 4), nil },
		"level1":   func(w io.Writer) (*Writer, error) { return NewWriterLevel(w, 1) },
		"level9":   func(w io.Writer) (*Writer, error) { return NewParallelWriterLevel(w, 9, 3) },
	}
	for pname, data := range payloads() {
		for wname, mk := range writers {
			for _, chunk := range []int{0, 7} { // 0: one Write; 7: many small ones
				name := fmt.Sprintf("%s/%s/chunk%d", pname, wname, chunk)
				t.Run(name, func(t *testing.T) {
					path := filepath.Join(t.TempDir(), "x.gz")
					fh, err := os.Create(path)
					if err != nil {
						t.Fatal(err)
					}
					w, err := mk(fh)
					if err != nil {
						t.Fatal(err)
					}
					if chunk == 0 {
						w.Write(data)
					} else {
						for i := 0; i < len(data); i += chunk {
							w.Write(data[i:min(len(data), i+chunk)])
						}
					}
					if err := w.Close(); err != nil {
						t.Fatal(err)
					}
					fh.Close()
					run(t, bin, "-t", path)
					if got := run(t, bin, "-d", "-c", path); !bytes.Equal(got, data) {
						t.Errorf("bgzip -d gives %d bytes, want the %d written", len(got), len(data))
					}
				})
			}
		}
	}
}

// What bgzip writes, at any level or thread count, and streams it wrote
// separately and then concatenated, cghts reads back exactly.
func TestWeReadBgzipOutput(t *testing.T) {
	bin := needBgzip(t)
	compress := func(t *testing.T, data []byte, args ...string) []byte {
		t.Helper()
		in := filepath.Join(t.TempDir(), "in")
		if err := os.WriteFile(in, data, 0o644); err != nil {
			t.Fatal(err)
		}
		return run(t, bin, append(args, "-c", in)...)
	}
	readAll := func(t *testing.T, gz []byte) []byte {
		t.Helper()
		got, err := io.ReadAll(NewReader(bytes.NewReader(gz)))
		if err != nil {
			t.Fatal(err)
		}
		return got
	}
	ps := payloads()
	for pname, data := range ps {
		for _, args := range [][]string{nil, {"-l", "1"}, {"-l", "9"}, {"-@", "4"}, {"-l", "0"}} {
			t.Run(fmt.Sprintf("%s%v", pname, args), func(t *testing.T) {
				if got := readAll(t, compress(t, data, args...)); !bytes.Equal(got, data) {
					t.Errorf("read %d bytes, want %d", len(got), len(data))
				}
			})
		}
	}
	t.Run("concatenated", func(t *testing.T) {
		parts := [][]byte{ps["short"], ps["text"], ps["empty"], ps["random"]}
		var gz, want []byte
		for _, p := range parts {
			gz = append(gz, compress(t, p)...)
			want = append(want, p...)
		}
		// bgzip itself is the reference for what a concatenation means.
		path := filepath.Join(t.TempDir(), "cat.gz")
		os.WriteFile(path, gz, 0o644)
		if ref := run(t, bin, "-d", "-c", path); !bytes.Equal(ref, want) {
			t.Fatalf("test setup: bgzip -d of the concatenation is not the parts joined")
		}
		if got := readAll(t, gz); !bytes.Equal(got, want) {
			t.Errorf("read %d bytes, want %d", len(got), len(want))
		}
	})
}

// A .gzi lists the same blocks htslib's does, byte for byte, for a file
// either tool compressed; and seeking by uncompressed offset through it
// returns what bgzip -b/-s returns.
func TestGZIndexMatchesBgzip(t *testing.T) {
	bin := needBgzip(t)
	data := payloads()["text"]
	for _, who := range []string{"bgzip", "cghts"} {
		t.Run(who, func(t *testing.T) {
			dir := t.TempDir()
			path := filepath.Join(dir, "x.gz")
			if who == "bgzip" {
				in := filepath.Join(dir, "x")
				os.WriteFile(in, data, 0o644)
				run(t, bin, "-i", in) // writes x.gz and x.gz.gzi
			} else {
				fh, _ := os.Create(path)
				w := NewWriter(fh)
				w.Write(data)
				if err := w.Close(); err != nil {
					t.Fatal(err)
				}
				fh.Close()
				run(t, bin, "-r", path) // htslib indexes the cghts file
			}
			htsGZI, err := os.ReadFile(path + ".gzi")
			if err != nil {
				t.Fatal(err)
			}

			fh, _ := os.Open(path)
			ir := NewIndexingReader(fh)
			if _, err := io.Copy(io.Discard, ir); err != nil {
				t.Fatal(err)
			}
			fh.Close()
			ours := filepath.Join(dir, "ours.gzi")
			if err := WriteGZIndex(ours, ir.Blocks()); err != nil {
				t.Fatal(err)
			}
			if b, _ := os.ReadFile(ours); !bytes.Equal(b, htsGZI) {
				t.Errorf("cghts .gzi (%d bytes, %d blocks) differs from htslib's (%d bytes)", len(b), len(ir.Blocks()), len(htsGZI))
			}

			r, err := OpenIndexedReader(path) // loads htslib's .gzi
			if err != nil {
				t.Fatal(err)
			}
			defer r.Close()
			rng := rand.New(rand.NewPCG(13, 14))
			offs := []int{0, 65279, 65280, 65281, len(data) - 1}
			for range 40 {
				offs = append(offs, rng.IntN(len(data)))
			}
			for _, off := range offs {
				size := min(1+rng.IntN(200_000), len(data)-off)
				want := run(t, bin, "-d", "-c", "-b", strconv.Itoa(off), "-s", strconv.Itoa(size), path)
				if _, err := r.Seek(int64(off), io.SeekStart); err != nil {
					t.Fatal(err)
				}
				got := make([]byte, size)
				if _, err := io.ReadFull(r, got); err != nil {
					t.Fatalf("read %d at %d: %v", size, off, err)
				}
				if !bytes.Equal(got, want) {
					t.Fatalf("Seek(%d) + %d bytes differs from bgzip -b %d -s %d", off, size, off, size)
				}
				if !slices.Equal(got, data[off:off+size]) {
					t.Fatalf("Seek(%d) differs from the input", off)
				}
			}
		})
	}
}
