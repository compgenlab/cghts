package codec

import (
	"bytes"
	"fmt"
	"github.com/compgenlab/cghts/internal/reftool"
	"math/rand/v2"
	"os"
	"os/exec"
	"strings"
	"testing"
)

// Regression tests for codec output htslib could not read, or htslib output
// cghts misread. Each was found by decoding through htscodecs, the library
// htslib uses (see TestEncodersAgreeWithHtscodecs). The end-to-end checks are
// the CRAM tests against samtools; these pin each cause without samtools.

// An htslib-written tok3 stream: arithmetic coder, PACK + RLE + order 1. The
// order-1 RLE decoder never decremented its run counter, so the first run
// filled the rest of the output; archive-profile CRAM 3.1 read names failed.
func TestArithPackRLEOrder1FromHtslib(t *testing.T) {
	in, err := os.ReadFile("testdata/htscodecs/arith_pack_rle_o1.bin")
	if err != nil {
		t.Fatal(err)
	}
	want, err := os.ReadFile("testdata/htscodecs/arith_pack_rle_o1.out")
	if err != nil {
		t.Fatal(err)
	}
	if in[0] != arithOrderPack|arithOrderRLE|0x01 {
		t.Fatalf("fixture flags %02x, want PACK|RLE|O1", in[0])
	}
	got, err := DecodeArithDynamic(in)
	if err != nil {
		t.Fatal(err)
	}
	if !bytes.Equal(got, want) {
		t.Errorf("decoded %d bytes differing from htscodecs' %d", len(got), len(want))
	}
}

// An htslib-written block: rANS Nx16, RLE, 32-way interleaving. The RLE
// meta is coded at the block's own width; decoding it 4-way gave the right
// length but the wrong run lengths, and samtools' default CRAM 3.1 failed to
// read once a slice was large enough for htslib to choose this.
func TestNx16RLEX32FromHtslib(t *testing.T) {
	in, err := os.ReadFile("testdata/htscodecs/nx16_rle_x32.bin")
	if err != nil {
		t.Fatal(err)
	}
	want, err := os.ReadFile("testdata/htscodecs/nx16_rle_x32.out")
	if err != nil {
		t.Fatal(err)
	}
	if in[0] != ransOrderRLE|ransOrderX32 {
		t.Fatalf("fixture flags %02x, want RLE|X32", in[0])
	}
	got, err := DecodeRansNx16(in)
	if err != nil || !bytes.Equal(got, want) {
		t.Errorf("decoded %d bytes (%v), htscodecs %d", len(got), err, len(want))
	}
}

// One distinct symbol packs to nothing, and htscodecs will not rANS-decode
// zero bytes: the empty payload must be flagged CAT, as htslib writes it.
func TestNx16SingleSymbolPackIsCat(t *testing.T) {
	data := bytes.Repeat([]byte{6}, 200)
	enc := EncodeRansNx16(data)
	if enc[0]&ransOrderPack != 0 && enc[0]&ransOrderCat == 0 {
		t.Errorf("single-symbol PACK without CAT: flags %02x", enc[0])
	}
	if got, err := DecodeRansNx16(enc); err != nil || !bytes.Equal(got, data) {
		t.Errorf("round trip: %v", err)
	}
}

// A digit run starting with 0 -- a bare "0" included -- is DIGITS0. Plain
// DIGITS means [1-9][0-9]* and htscodecs prints its value 0 as nothing.
func TestTokenizeZeroIsDigits0(t *testing.T) {
	for name, wantPad := range map[string]int{"read.0": 1, "read.00": 2, "read.007": 3} {
		toks := tokenizeName(name)
		last := toks[len(toks)-1]
		if last.tokType != tokDigits0 || last.padLen != wantPad {
			t.Errorf("%q: last token type %d pad %d, want DIGITS0 pad %d", name, last.tokType, last.padLen, wantPad)
		}
	}
	if toks := tokenizeName("read.10"); toks[len(toks)-1].tokType != tokDigits {
		t.Errorf("read.10: want DIGITS")
	}
}

// The first name has no earlier name to refer to: its distance must be 0.
// htscodecs refuses a distance greater than the name's index, while cghts's
// decoder clamps it -- so a round trip here proves nothing, and the stored
// distance is read directly from the token-0 DIFF stream.
func TestTok3FirstNameDistanceZero(t *testing.T) {
	enc := EncodeNameTokenizer([]string{"a1", "a2", "a3"})
	o := 9
	for o < len(enc) {
		ttype := enc[o]
		o++
		n, clen := varGetU32(enc[o:])
		o += n
		if ttype&15 == tokDiff && ttype&0x40 == 0 {
			dists, err := DecodeRansNx16(enc[o : o+int(clen)])
			if err != nil {
				t.Fatal(err)
			}
			if got := uint32(dists[0]) | uint32(dists[1])<<8 | uint32(dists[2])<<16 | uint32(dists[3])<<24; got != 0 {
				t.Errorf("first name's distance is %d, want 0", got)
			}
			return
		}
		o += int(clen)
	}
	t.Fatal("no DIFF distance stream found")
}

// TestEncodersAgreeWithHtscodecs decodes cghts's encoder output with
// htscodecs itself. It needs the small decoder in testdata/htscodecs/hdec.c,
// built against libhtscodecs (apt install libhtscodecs-dev):
//
//	gcc -O1 -o hdec testdata/htscodecs/hdec.c -lhtscodecs
//	HTSCODECS_DECODER=$PWD/hdec go test ./htsio/codec -run Htscodecs
//
// and skips otherwise. It found every bug the tests above pin.
func TestEncodersAgreeWithHtscodecs(t *testing.T) {
	bin := reftool.Env(t, "HTSCODECS_DECODER", "an htscodecs decoder built from testdata/htscodecs/hdec.c")
	decode := func(method string, in []byte) ([]byte, error) {
		cmd := exec.Command(bin, method)
		cmd.Stdin = bytes.NewReader(in)
		return cmd.Output()
	}
	r := rand.New(rand.NewPCG(1, 2))
	inputs := map[string][]byte{}
	for _, n := range []int{1, 2, 3, 4, 5, 15, 16, 17, 31, 32, 33, 64, 65, 200, 1000, 70000} {
		mk := func(f func(i int) byte) []byte {
			b := make([]byte, n)
			for i := range b {
				b[i] = f(i)
			}
			return b
		}
		inputs[fmt.Sprintf("const%d", n)] = mk(func(int) byte { return 9 })
		inputs[fmt.Sprintf("acgt%d", n)] = mk(func(int) byte { return "ACGT"[r.IntN(4)] })
		inputs[fmt.Sprintf("rand%d", n)] = mk(func(int) byte { return byte(r.Uint32()) })
		inputs[fmt.Sprintf("runs%d", n)] = mk(func(i int) byte { return byte(i / 37 % 3) })
		v := 30
		inputs[fmt.Sprintf("qual%d", n)] = mk(func(int) byte { v = max(2, min(40, v+r.IntN(5)-2)); return byte(33 + v) })
	}
	for name, d := range inputs {
		for method, enc := range map[string]func([]byte) []byte{
			"r4x8 o0": func(d []byte) []byte { return EncodeRans4x8(d, 0) },
			"r4x8 o1": func(d []byte) []byte { return EncodeRans4x8(d, 1) },
			"r4x16":   EncodeRansNx16,
		} {
			got, err := decode(strings.Fields(method)[0], enc(d))
			if err != nil || !bytes.Equal(got, d) {
				t.Errorf("%s of %s: htscodecs gives %d bytes (%v), want %d", method, name, len(got), err, len(d))
			}
		}
	}
	nameSets := [][]string{{"a", "a", "b"}, {"x", "y0", "y00", "y1", "z9", "z10", "z0099", "z0100"},
		{"n4294967295", "n4294967296", "n99999999999", "n1"}, {"a:b:c", "a:b", "a", "q.1.2.3", "q.1.3"}}
	for _, f := range []string{"r%05d", "read.%d", "SRR123.%d/1", "A00123:45:HXXXXDSXY:1:1101:%d:1000", "%d", "0%d"} {
		var set []string
		for i := range 300 {
			set = append(set, fmt.Sprintf(f, i))
		}
		nameSets = append(nameSets, set)
	}
	for _, set := range nameSets {
		got, err := decode("tok3", EncodeNameTokenizer(set))
		if want := strings.Join(set, "\x00") + "\x00"; err != nil || string(got) != want {
			t.Errorf("tok3 of %q...: htscodecs gives a different result (%v)", set[0], err)
		}
	}
	for _, nr := range []int{1, 3, 100, 2000} {
		var quals []byte
		var lens []int
		for range nr {
			l, v := 50+r.IntN(100), 30
			for range l {
				v = max(2, min(40, v+r.IntN(5)-2))
				quals = append(quals, byte(v))
			}
			lens = append(lens, l)
		}
		if c := EncodeFqzcomp(quals, lens); c != nil {
			if got, err := decode("fqz", c); err != nil || !bytes.Equal(got, quals) {
				t.Errorf("fqzcomp of %d reads: htscodecs disagrees (%v)", nr, err)
			}
		}
	}
}
