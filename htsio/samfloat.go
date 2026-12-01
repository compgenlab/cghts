package htsio

import (
	"math"
	"strconv"
)

// FormatFloatTag renders a binary float tag (type f) as SAM text the way
// samtools does: htslib formats it with C's "%g" (sam.h, bam_aux_get_str),
// six significant digits. The shortest exact float32 text cghts used before
// read the same value back but did not match samtools' output.
func FormatFloatTag(f float32) string {
	return cG(float64(f))
}

// FormatFloatArrayElem renders one element of a B:f array as samtools does.
// htslib formats array elements with kputd (kstring.c), not "%g": the same
// six significant digits, but by its own rounding path between 0.0001 and
// 999999, which this follows step for step.
func FormatFloatArrayElem(f float32) string {
	return kputd(float64(f))
}

// cG is C's printf("%g", d): six significant digits, exponent form outside
// [1e-4, 1e6), trailing zeros dropped, and C's spellings of the specials.
func cG(d float64) string {
	switch {
	case math.IsNaN(d):
		if math.Signbit(d) {
			return "-nan"
		}
		return "nan"
	case math.IsInf(d, 1):
		return "inf"
	case math.IsInf(d, -1):
		return "-inf"
	}
	// Go's 'g' at precision 6 chooses %e/%f by the same exponent rule as C,
	// rounds the exact binary value correctly as glibc does, drops trailing
	// zeros and writes at least two exponent digits.
	return strconv.FormatFloat(d, 'g', 6, 64)
}

// kputd ports htslib's kputd (kstring.c) literally -- the same 21-byte
// buffer, pointer moves and end-trimming -- so that it rounds and trims
// exactly as samtools does. Indices stand for the C pointers cp, ep, xp.
func kputd(d float64) string {
	if d == 0 {
		if math.Signbit(d) {
			return "-0"
		}
		return "0"
	}
	sign := ""
	if d < 0 {
		sign = "-"
		d = -d
	}
	if !(d >= 0.0001 && d <= 999999) {
		return sign + cG(d) // "We let stdio handle the exponent cases"
	}
	var buf [21]byte
	cp := 20
	var i uint32
	rint := func(x float64) uint32 { return uint32(math.RoundToEven(x)) } // C rint, default rounding
	switch {
	case d < 0.001:
		i, cp = rint(d*1000000000), cp-1
	case d < 0.01:
		i, cp = rint(d*100000000), cp-2
	case d < 0.1:
		i, cp = rint(d*10000000), cp-3
	case d < 1:
		i, cp = rint(d*1000000), cp-4
	case d < 10:
		i, cp = rint(d*100000), cp-5
	case d < 100:
		i, cp = rint(d*10000), cp-6
	case d < 1000:
		i, cp = rint(d*1000), cp-7
	case d < 10000:
		i, cp = rint(d*100), cp-8
	case d < 100000:
		i, cp = rint(d*10), cp-9
	default:
		i, cp = rint(d), cp-10
	}
	two := func(v uint32) {
		cp -= 2
		buf[cp] = byte('0' + v/10%10)
		buf[cp+1] = byte('0' + v%10)
	}
	two(i % 100)
	i /= 100
	two(i % 100)
	i /= 100
	two(i % 100)
	if i >= 100 { // rounding carried into a seventh digit
		cp--
		buf[cp] = byte('0' + i/100)
	}
	p := 20 - cp
	var ep int
	if p <= 10 { // d < 1
		ep = cp + 5
		for p < 10 {
			cp--
			buf[cp] = '0'
			p++
		}
		cp--
		buf[cp] = '.'
		cp--
		buf[cp] = '0'
	} else {
		cp--
		xp := cp
		ep = cp + 6
		for p > 10 {
			buf[xp] = buf[xp+1]
			xp++
			p--
		}
		buf[xp] = '.'
	}
	for buf[ep] == '0' && ep > cp {
		ep--
	}
	if buf[ep] != 0 && buf[ep] != '.' {
		ep++
	}
	return sign + string(buf[cp:ep])
}
