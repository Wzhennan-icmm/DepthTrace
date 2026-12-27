package main

// Fast DEFLATE encoder for BGZF blocks: compression level 1, the default of
// all outputs. The text of depth files is very regular, which two matchers
// make use of:
//
//   - match (any data) looks at the distance of the last match first: columns
//     repeat from one line to the next. Only then it asks a hash table.
//   - siteZip (per-base depth, sites.go) does not search at all: a line repeats
//     the last line that had the same depth, but for the digits of the
//     position.
//
// The result goes out as one block with its own Huffman codes (or the fixed
// codes, or stored, if that is smaller).

import (
	"encoding/binary"
	"math/bits"
	"slices"
)

const (
	maxMatch = 258
	hashBits = 13
	numLit   = 286
	numDist  = 30
	// maxCode limits the length of the codes (15 would be allowed), so that a
	// literal and a match fit the bit buffer together: 3 x 12 + 5 + 13 bits.
	maxCode = 12
)

// deflater compresses one block at a time. It is large: keep and reuse it.
//
// A block is a list of sequences: a run of literals, then a match. Literals
// are not copied, the sequence says where they are in the data:
//
//	[15:0] start and [31:16] number of the literals, [39:32] length of the
//	match - 3, [44:40] distance symbol, [57:45] distance extra bits
//
// After the last match come the literals from tail on.
type deflater struct {
	seq   []uint64
	tail  int
	litF  [numLit]uint32
	distF [numDist]uint32
	hash  [1 << hashBits]uint16

	// codes: bits << 8 | number of bits
	litC  [numLit]uint32
	lenC  [256]uint32 // of length-3, with the extra bits
	distC [numDist]uint32
	lens  [numLit + numDist]uint8
}

var (
	lenSym  [256]uint8 // length-3 -> length symbol - 257
	distSym [512]uint8 // distance-1 < 256, or 256 + (distance-1)>>7 -> symbol
	fixedLC [numLit]uint32
	fixedDC [numDist]uint32
)

func init() {
	for s := range lenBase {
		n := 1 << lenExtra[s]
		for k := 0; k < n && int(lenBase[s])-3+k < 256; k++ {
			lenSym[int(lenBase[s])-3+k] = uint8(s) // 258 is written last: symbol 285
		}
	}
	for s := range distBase {
		for d := int(distBase[s]) - 1; d < int(distBase[s])-1+1<<distExtra[s]; d++ {
			if d < 256 {
				distSym[d] = uint8(s)
			} else {
				distSym[256+d>>7] = uint8(s)
			}
		}
	}
	var l [288]uint8
	for s := range l {
		switch {
		case s < 144:
			l[s] = 8
		case s < 256:
			l[s] = 9
		case s < 280:
			l[s] = 7
		default:
			l[s] = 8
		}
	}
	var c [288]uint32
	assignCodes(c[:], l[:])
	copy(fixedLC[:], c[:])
	for s := range fixedDC {
		fixedDC[s] = uint32(bits.Reverse8(uint8(s))>>3)<<8 | 5
	}
}

func (d *deflater) reset() {
	d.seq = d.seq[:0]
	d.litF = [numLit]uint32{}
	d.distF = [numDist]uint32{}
}

func distSymbol(dist int) uint8 {
	x := uint(dist - 1)
	if x < 256 {
		return distSym[x]
	}
	return distSym[(256+x>>7)&511]
}

// add appends a sequence: the literals b[from:at], and at b[at:] a match of n
// bytes (3..258), dist bytes back (1..32768).
func (d *deflater) add(b []byte, from, at, n, dist int) {
	for _, c := range b[from:at] {
		d.litF[c]++
	}
	l := uint8(n - 3)
	s := distSymbol(dist)
	d.litF[257+int(lenSym[l])]++
	d.distF[s]++
	d.seq = append(d.seq, uint64(from)|uint64(at-from)<<16|uint64(l)<<32|uint64(s)<<40|uint64(uint32(dist)-uint32(distBase[s]))<<45)
}

// finish: the bytes from from on are literals.
func (d *deflater) finish(b []byte, from int) {
	d.tail = from
	for _, c := range b[from:] {
		d.litF[c]++
	}
}

// matchLen returns how many bytes from b[j:] on equal those from b[i:] on,
// j < i, up to n; i+n <= len(b).
func matchLen(b []byte, j, i, n int) int {
	k := 0
	for ; k+8 <= n; k += 8 {
		if x := binary.LittleEndian.Uint64(b[i+k:]) ^ binary.LittleEndian.Uint64(b[j+k:]); x != 0 {
			return k + bits.TrailingZeros64(x)>>3
		}
	}
	for ; k < n && b[i+k] == b[j+k]; k++ {
	}
	return k
}

// match finds the sequences of arbitrary data, at most 65535 bytes.
func (d *deflater) match(b []byte) {
	d.reset()
	d.hash = [1 << hashBits]uint16{}
	h := func(x uint32) uint32 { return x * 0x9E3779B1 >> (32 - hashBits) }
	i, start, last, miss := 0, 0, 0, 0
	for i+8 <= len(b) {
		x := binary.LittleEndian.Uint32(b[i:])
		j := i - last
		if last == 0 || binary.LittleEndian.Uint32(b[j:]) != x {
			e := &d.hash[h(x)&(1<<hashBits-1)]
			j = int(*e)
			*e = uint16(i)
			if j >= i || i-j > window || binary.LittleEndian.Uint32(b[j:]) != x {
				miss++
				i += 1 + miss>>6 // faster through data that does not compress
				continue
			}
		}
		n := 4 + matchLen(b, j+4, i+4, min(maxMatch, len(b)-i)-4)
		// backwards over literals not written yet
		for i > start && j > 0 && n < maxMatch && b[i-1] == b[j-1] {
			i--
			j--
			n++
		}
		last = i - j
		d.add(b, start, i, n, last)
		miss = 0
		if i+n+4 <= len(b) {
			d.hash[h(binary.LittleEndian.Uint32(b[i+1:]))&(1<<hashBits-1)] = uint16(i + 1)
			d.hash[h(binary.LittleEndian.Uint32(b[i+n-1:]))&(1<<hashBits-1)] = uint16(i + n - 1)
		}
		i += n
		start = i
	}
	d.finish(b, start)
}

// ---------------------------------------------------------------------------
// Huffman codes

// codeLengths computes optimal code lengths of at most limit bits for the
// symbol frequencies freq. At least two symbols get a code.
func codeLengths(lens []uint8, freq []uint32, limit int) {
	clear(lens)
	var kb [numLit]uint32
	key := kb[:0] // frequency << 9 | symbol
	for s, f := range freq {
		if f > 0 {
			key = append(key, f<<9|uint32(s))
		}
	}
	for s := 0; len(key) < 2; s++ {
		if freq[s] == 0 {
			key = append(key, 1<<9|uint32(s))
		}
	}
	if len(key) <= 24 {
		for i := 1; i < len(key); i++ {
			for j := i; j > 0 && key[j] < key[j-1]; j-- {
				key[j], key[j-1] = key[j-1], key[j]
			}
		}
	} else {
		slices.Sort(key)
	}
	// Moffat and Katajainen, in place: a holds weights, then parents, then
	// depths
	n := len(key)
	var ab [numLit]uint32
	a := ab[:n]
	for i, k := range key {
		a[i] = k >> 9
	}
	a[0] += a[1]
	root, leaf := 0, 2
	for next := 1; next < n-1; next++ {
		if leaf >= n || a[root] < a[leaf] {
			a[next] = a[root]
			a[root] = uint32(next)
			root++
		} else {
			a[next] = a[leaf]
			leaf++
		}
		if leaf >= n || root < next && a[root] < a[leaf] {
			a[next] += a[root]
			a[root] = uint32(next)
			root++
		} else {
			a[next] += a[leaf]
			leaf++
		}
	}
	a[n-2] = 0
	for next := n - 3; next >= 0; next-- {
		a[next] = a[a[next]] + 1
	}
	var count [33]int // number of codes of every length
	avail, used, depth := 1, 0, 0
	for root = n - 2; avail > 0; depth++ {
		for root >= 0 && a[root] == uint32(depth) {
			used++
			root--
		}
		count[min(depth, 32)] += avail - used
		avail = 2 * used
		used = 0
	}
	// limit the length: too long codes become limit bits, which is too many
	// codes; make room by lengthening shorter ones
	total := 0
	for l := len(count) - 1; l > limit; l-- {
		count[limit] += count[l]
		count[l] = 0
	}
	for l := limit; l > 0; l-- {
		total += count[l] << (limit - l)
	}
	for ; total > 1<<limit; total-- {
		count[limit]--
		for l := limit - 1; l > 0; l-- {
			if count[l] > 0 {
				count[l]--
				count[l+1] += 2
				break
			}
		}
	}
	i := 0
	for l := limit; l > 0; l-- {
		for k := count[l]; k > 0; k-- {
			lens[key[i]&511] = uint8(l)
			i++
		}
	}
}

// assignCodes computes the canonical codes: reversed bits << 8 | length.
func assignCodes(codes []uint32, lens []uint8) {
	var count, next [17]uint32
	for _, l := range lens {
		count[l&15]++
	}
	count[0] = 0
	c := uint32(0)
	for l := 1; l < 16; l++ {
		c = (c + count[l-1]) << 1
		next[l] = c
	}
	for s, l := range lens {
		codes[s] = 0
		if l != 0 {
			codes[s] = uint32(bits.Reverse16(uint16(next[l&15]<<(16-uint(l)))))<<8 | uint32(l)
			next[l&15]++
		}
	}
}

// ---------------------------------------------------------------------------
// Output

type bitWriter struct {
	out  []byte // grown by the caller
	p    int
	bits uint64
	n    uint
}

// put writes n bits, at most 48.
func (w *bitWriter) put(b uint64, n uint) {
	w.bits |= b << (w.n & 63)
	w.n += n
	binary.LittleEndian.PutUint64(w.out[w.p:], w.bits)
	w.p += int(w.n >> 3)
	w.bits >>= w.n & 56
	w.n &= 7
}

// encode appends the sequences found last as one DEFLATE block of raw data b.
func (d *deflater) encode(dst, b []byte) []byte {
	d.litF[256] = 1
	litL, distL := d.lens[:numLit], d.lens[numLit:]
	codeLengths(litL, d.litF[:], maxCode)
	codeLengths(distL, d.distF[:], maxCode)

	// code lengths, run-length coded
	hlit, hdist := numLit, numDist
	for hlit > 257 && litL[hlit-1] == 0 {
		hlit--
	}
	for hdist > 1 && distL[hdist-1] == 0 {
		hdist--
	}
	var seq [numLit + numDist]uint8
	copy(seq[:], litL[:hlit])
	copy(seq[hlit:], distL[:hdist])
	var rle [numLit + numDist]uint16 // symbol | extra bits << 8
	var preF [19]uint32
	nr := 0
	for i, tot := 0, hlit+hdist; i < tot; {
		v := seq[i]
		run := 1
		for i+run < tot && seq[i+run] == v {
			run++
		}
		i += run
		if v == 0 {
			for run >= 11 {
				k := min(run, 138)
				rle[nr] = 18 | uint16(k-11)<<8
				preF[18]++
				nr++
				run -= k
			}
			if run >= 3 {
				rle[nr] = 17 | uint16(run-3)<<8
				preF[17]++
				nr++
				run = 0
			}
		} else {
			rle[nr] = uint16(v)
			preF[v]++
			nr++
			run--
			for run >= 3 {
				k := min(run, 6)
				rle[nr] = 16 | uint16(k-3)<<8
				preF[16]++
				nr++
				run -= k
			}
		}
		for ; run > 0; run-- {
			rle[nr] = uint16(v)
			preF[v]++
			nr++
		}
	}
	var preL [19]uint8
	codeLengths(preL[:], preF[:], 7)
	hclen := 19
	for hclen > 4 && preL[preOrder[hclen-1]] == 0 {
		hclen--
	}

	// sizes in bits
	dyn := 17 + 3*hclen + 2*int(preF[16]) + 3*int(preF[17]) + 7*int(preF[18])
	for s, f := range preF {
		dyn += int(f) * int(preL[s])
	}
	fix, extra := 3, 0
	for s, f := range d.litF {
		dyn += int(f) * int(litL[s])
		fix += int(f) * int(fixedLC[s]&255)
		if s > 256 {
			extra += int(f) * int(lenExtra[s-257])
		}
	}
	for s, f := range d.distF {
		dyn += int(f) * int(distL[s])
		fix += int(f) * 5
		extra += int(f) * int(distExtra[s])
	}
	size := (min(dyn, fix)+extra)/8 + 1
	if size >= len(b)+5 {
		dst = append(dst, 1, byte(len(b)), byte(len(b)>>8), ^byte(len(b)), ^byte(len(b)>>8))
		return append(dst, b...)
	}
	start := len(dst)
	dst = slices.Grow(dst, size+16)
	w := bitWriter{out: dst[:start+size+16], p: start}
	if fix <= dyn {
		w.put(1|1<<1, 3)
		d.litC, d.distC = fixedLC, fixedDC
	} else {
		assignCodes(d.litC[:], litL)
		assignCodes(d.distC[:], distL)
		var preC [19]uint32
		assignCodes(preC[:], preL[:])
		w.put(1|2<<1|uint64(hlit-257)<<3|uint64(hdist-1)<<8|uint64(hclen-4)<<13, 17)
		for _, s := range preOrder[:hclen] {
			w.put(uint64(preL[s]), 3)
		}
		for _, r := range rle[:nr] {
			s := r & 255
			w.put(uint64(preC[s]>>8), uint(preC[s]&255))
			switch s {
			case 16:
				w.put(uint64(r>>8), 2)
			case 17:
				w.put(uint64(r>>8), 3)
			case 18:
				w.put(uint64(r>>8), 7)
			}
		}
	}
	for l := range d.lenC {
		s := lenSym[l]
		c := d.litC[257+int(s)]
		x := uint32(l) + 3 - uint32(lenBase[s])
		d.lenC[l] = (c>>8|x<<(c&255))<<8 | (c&255 + uint32(lenExtra[s]))
	}
	out, p, acc, n := w.out, w.p, w.bits, w.n
	for _, q := range d.seq {
		at := int(q & 0xffff)
		lit := b[at : at+int(q>>16&0xffff)]
		for len(lit) > 1 { // leave one to go with the match, or none
			c, x := d.litC[lit[0]], d.litC[lit[1]]
			acc |= (uint64(c>>8) | uint64(x>>8)<<(c&31)) << (n & 63)
			n += uint(c&255) + uint(x&255)
			lit = lit[2:]
			binary.LittleEndian.PutUint64(out[p:], acc)
			p += int(n >> 3)
			acc >>= n & 56
			n &= 7
		}
		if len(lit) > 0 {
			c := d.litC[lit[0]]
			acc |= uint64(c>>8) << (n & 63)
			n += uint(c & 255)
		}
		s := q >> 40 & 31
		if s >= numDist {
			panic("deflate: bad sequence")
		}
		c, x := d.lenC[q>>32&255], d.distC[s]
		acc |= (uint64(c>>8) | (uint64(x>>8)|q>>45<<(x&31))<<(c&31)) << (n & 63)
		n += uint(c&255) + uint(x&255) + uint(distExtra[s])
		binary.LittleEndian.PutUint64(out[p:], acc)
		p += int(n >> 3)
		acc >>= n & 56
		n &= 7
	}
	for _, x := range b[d.tail:] {
		c := d.litC[x]
		acc |= uint64(c>>8) << (n & 63)
		n += uint(c & 255)
		binary.LittleEndian.PutUint64(out[p:], acc)
		p += int(n >> 3)
		acc >>= n & 56
		n &= 7
	}
	w.p, w.bits, w.n = p, acc, n
	c := d.litC[256]
	w.put(uint64(c>>8), uint(c&255))
	if w.n > 0 {
		w.p++
	}
	return dst[:w.p]
}
