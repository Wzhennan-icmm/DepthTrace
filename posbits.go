package main

// Sets of positions as bits: position i is bit i%64 of word i/64. With a
// minimum base quality, what a read counts is scattered over many short
// blocks; a set of the positions costs the same whatever they look like.

import (
	"encoding/binary"
	"math/bits"
)

// cntSlack is the number of entries that a counter array needs after its
// positions, and that addBits may touch.
const cntSlack = 64

// wordsFor returns b with room for n positions; its contents are undefined.
func wordsFor(b []uint64, n int) []uint64 {
	k := (n + 63) >> 6
	if cap(b) < k {
		return make([]uint64, k, k+k/2)
	}
	return b[:k]
}

// qualBits makes w the set of the bases with quality lo or more, but less than
// hi, lo >= 0; w must have room for len(q) positions.
func qualBits(w []uint64, q []byte, lo, hi int) {
	n := len(q)
	if n == 0 {
		return
	}
	lo = min(lo, 256)
	hi = min(hi, 256)
	if lo >= hi {
		clear(w[:(n+63)>>6])
		return
	}
	if useSimd {
		k := (n + 31) >> 5
		if cap(q) >= k<<5 { // what follows q can be read
			qualbits32(&w[0], &q[0], k, uint32(lo), uint32(hi-lo-1))
		} else {
			var end [64]byte
			f := n >> 6 << 6
			if f > 0 {
				qualbits32(&w[0], &q[0], f>>5, uint32(lo), uint32(hi-lo-1))
			}
			copy(end[:], q[f:])
			qualbits32(&w[f>>6], &end[0], 2, uint32(lo), uint32(hi-lo-1))
		}
	} else {
		qualBitsGo(w, q, uint64(lo), uint64(hi))
	}
	if n&63 != 0 {
		w[n>>6] &= 1<<(n&63) - 1
	}
}

func qualBitsGo(w []uint64, q []byte, lo, hi uint64) {
	const ones, high = 0x01010101_01010101, 0x80808080_80808080
	swar := lo < 128 && (hi <= 128 || hi == 256)
	var end [8]byte
	for i := 0; i < len(q); i += 64 {
		var x uint64
		for k := 0; k < 64 && i+k < len(q); k += 8 {
			var v uint64
			if i+k+8 <= len(q) {
				v = binary.LittleEndian.Uint64(q[i+k:])
			} else {
				end = [8]byte{}
				copy(end[:], q[i+k:])
				v = binary.LittleEndian.Uint64(end[:])
			}
			var m uint64 // top bit of every byte
			if swar && v&high == 0 {
				m = (v | high) - lo*ones
				if hi <= 128 {
					m &^= (v | high) - hi*ones
				}
				m &= high
			} else {
				for j := 0; j < 64; j += 8 {
					if c := v >> j & 255; c >= lo && c < hi {
						m |= 0x80 << j
					}
				}
			}
			x |= (m >> 7 * 0x01020408_10204080) >> 56 << k
		}
		w[i>>6] = x
	}
}

// setBits adds the positions [a, b).
func setBits(w []uint64, a, b int) {
	for a < b {
		k := min(b-a, 64-a&63)
		w[a>>6] |= ^uint64(0) >> (64 - k) << (a & 63)
		a += k
	}
}

// clearBits removes the positions [a, b).
func clearBits(w []uint64, a, b int) {
	for a < b {
		k := min(b-a, 64-a&63)
		w[a>>6] &^= ^uint64(0) >> (64 - k) << (a & 63)
		a += k
	}
}

// orBits adds position d+i for every position s+i in src, 0 <= i < n.
func orBits(w []uint64, d int, src []uint64, s, n int) {
	for n > 0 {
		k := min(n, 64-d&63)
		x := src[s>>6] >> (s & 63)
		if r := 64 - s&63; r < k {
			x |= src[s>>6+1] << r
		}
		w[d>>6] |= x & (^uint64(0) >> (64 - k)) << (d & 63)
		d += k
		s += k
		n -= k
	}
}

// bitsAt returns the positions a, ..., a+63, as far as w has them.
func bitsAt(w []uint64, a int) uint64 {
	i, r := a>>6, uint(a&63)
	if i >= len(w) {
		return 0
	}
	x := w[i] >> r
	if r > 0 && i+1 < len(w) {
		x |= w[i+1] << (64 - r)
	}
	return x
}

// countBits returns the number of positions in [a, b).
func countBits(w []uint64, a, b int) int {
	n := 0
	for a < b {
		k := min(b-a, 64-a&63)
		n += bits.OnesCount64(w[a>>6] >> (a & 63) << (64 - k))
		a += k
	}
	return n
}

// endOfBits returns the last position + 1, or 0 if there is none.
func endOfBits(w []uint64) int {
	for i := len(w) - 1; i >= 0; i-- {
		if w[i] != 0 {
			return i<<6 + bits.Len64(w[i])
		}
	}
	return 0
}

// addBits adds one to cnt[i-a] for every position i in [a, b). cnt must have
// cntSlack more entries.
func addBits(cnt []int32, w []uint64, a, b int) {
	var buf [8]uint64
	for a < b {
		n := min(b-a, 512)
		k := (n + 63) >> 6
		if r := uint(a & 63); r == 0 {
			copy(buf[:k], w[a>>6:])
		} else {
			for i := range buf[:k] {
				buf[i] = bitsAt(w, a+i<<6)
			}
		}
		if n&63 != 0 {
			buf[k-1] &= 1<<(n&63) - 1
		}
		if useSimd {
			_ = cnt[(n+31)&^31-1]
			bitadd32(&cnt[0], &buf[0], (n+31)>>5)
		} else {
			for i, x := range buf[:k] {
				c := (*[64]int32)(cnt[i<<6:])
				for j := 0; j < 64 && x != 0; j += 4 {
					c[j&63] += int32(x & 1)
					c[(j+1)&63] += int32(x >> 1 & 1)
					c[(j+2)&63] += int32(x >> 2 & 1)
					c[(j+3)&63] += int32(x >> 3 & 1)
					x >>= 4
				}
			}
		}
		a += n
		if a < b {
			cnt = cnt[n:]
		}
	}
}

// bitSpans appends the blocks of the positions, with pos added.
func bitSpans(dst []span, w []uint64, pos int64) []span {
	end := len(w) << 6
	for i := 0; i < end; {
		x := bitsAt(w, i)
		if x == 0 {
			i += 64
			continue
		}
		i += bits.TrailingZeros64(x)
		s := i
		for i < end {
			k := bits.TrailingZeros64(^bitsAt(w, i))
			i += k
			if k < 64 {
				break
			}
		}
		i = min(i, end)
		dst = append(dst, span{pos + int64(s), pos + int64(i)})
	}
	return dst
}

// posCounts counts something at every position of a task. It costs nothing
// until used.
type posCounts struct {
	buf []int32 // 8 zeros, the counts, cntSlack
	on  bool
}

// get returns the counters of n positions, zero at first.
func (c *posCounts) get(n int) []int32 {
	if !c.on {
		c.on = true
		k := 8 + n + cntSlack
		if cap(c.buf) < k {
			c.buf = make([]int32, k)
		}
		c.buf = c.buf[:k]
		clear(c.buf)
	}
	return c.buf[8:]
}

// foldInto adds the counts, times sign, to the difference array d of n
// positions.
func (c *posCounts) foldInto(d []int32, n int, sign int32) {
	if !c.on || n == 0 {
		return
	}
	b := c.buf[7 : 8+n]
	d = d[:n]
	i := 0
	if useSimd && n >= simdMin {
		change8(&d[0], &b[1], n, sign)
		i = n &^ 7
	}
	for ; i < n; i++ {
		d[i] += sign * (b[i+1] - b[i])
	}
}

// alignBits makes w the set of the positions that an alignment counts,
// relative to its start: M, = and X where the base is in the set q (nil: all
// bases) of nq bases, and D if del is set. ref is its length on the reference.
func alignBits(w []uint64, cig []byte, ref int, q []uint64, nq int, del bool) []uint64 {
	w = wordsFor(w, ref)
	clear(w)
	x, i := 0, 0
	for ; len(cig) >= 4; cig = cig[4:] {
		v := binary.LittleEndian.Uint32(cig)
		l := int(v >> 4)
		switch v & 15 {
		case cMatch, cEqual, cDiff:
			if q == nil {
				setBits(w, x, x+l)
			} else {
				orBits(w, x, q, i, min(l, nq-i))
			}
			x += l
			i += l
		case cDel:
			if del {
				setBits(w, x, x+l)
			}
			x += l
		case cRefSkip:
			x += l
		case cIns, cSoft:
			i += l
		}
	}
	return w
}

// cigarLens are the numbers of bases of an alignment: on the reference, in
// the read, and deleted.
type cigarLens struct{ ref, query, del int }

// maxSet is the length of the longest alignment taken as a set of positions.
const maxSet = 1 << 24

// setCigar measures an alignment, and reports whether it is one to be taken
// as a set of positions: not too long, without introns, which would make it
// long, and without operations of length 0, which only the lists of blocks
// know.
func setCigar(cig []byte) (c cigarLens, ok bool) {
	for ; len(cig) >= 4; cig = cig[4:] {
		v := binary.LittleEndian.Uint32(cig)
		l := int(v >> 4)
		if l == 0 {
			return c, false
		}
		switch v & 15 {
		case cMatch, cEqual, cDiff:
			c.ref += l
			c.query += l
		case cDel:
			c.ref += l
			c.del += l
		case cIns, cSoft:
			c.query += l
		case cRefSkip:
			return c, false
		}
	}
	return c, c.ref <= maxSet
}
