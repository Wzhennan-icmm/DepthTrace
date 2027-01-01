package main

// Per-base output: lines "name \t position \t depth \n". Writing them, and
// compressing them in the same pass, is done by the workers.

import (
	"encoding/binary"
	"math/bits"
	"strconv"
)

// tailTab holds "\t<depth>\n" for small depths: up to seven bytes, and their
// number in the last one.
const numTail = 10000

var tailTab [numTail][8]byte

func init() {
	n := 1 // digits
	for d := range tailTab {
		if d == 10 || d == 100 || d == 1000 {
			n++
		}
		t := &tailTab[d]
		t[0], t[n+1], t[7] = '\t', '\n', byte(n+2)
		for i, x := n, d; i > 0; i-- {
			t[i] = byte('0' + x%10)
			x /= 10
		}
	}
}

// siteText writes the lines of consecutive positions.
type siteText struct {
	head  []byte // name, tab and the digits of the position; spare bytes
	n     int    // length of name, tab and digits
	first int    // where the digits begin
	pos   int64  // the position
	last  byte   // its last digit; the one in head is not kept up to date
}

func (s *siteText) init(name string, pos int64) {
	s.first = len(name) + 1
	s.head = append(append(s.head[:0], name...), '\t')
	s.set(pos)
}

func (s *siteText) set(pos int64) {
	s.pos = pos
	b := strconv.AppendInt(s.head[:s.first], pos, 10)
	s.n = len(b)
	s.last = b[s.n-1]
	s.head = append(b, make([]byte, 40)...)
}

// next moves on by one position.
func (s *siteText) next() {
	s.pos++
	if s.last != '9' {
		s.last++
		return
	}
	s.last = '0'
	for i := s.n - 2; i >= s.first; i-- {
		if s.head[i] != '9' {
			s.head[i]++
			return
		}
		s.head[i] = '0'
	}
	s.set(s.pos) // one digit more
}

// lines appends the lines of positions s.pos, s.pos+1, ... with depths d to
// dst, those with depth 0 only if zeros is set, as long as the text does not
// grow beyond limit bytes; 64 more must be allocated. It returns the number of
// depths used. For every line, tails gets the offset in dst where its depth
// begins (the tab).
func (s *siteText) lines(dst []byte, d []int32, zeros bool, limit int, tails *[]uint16) ([]byte, int) {
	o := len(dst)
	buf := dst[:cap(dst)]
	var tl []uint16
	if tails != nil {
		tl = (*tails)[:0]
	}
	i := 0
	for ; i < len(d); i++ {
		v := d[i]
		if v == 0 && !zeros {
			s.skip(d[i:])
			for i+1 < len(d) && d[i+1] == 0 {
				i++
			}
			continue
		}
		if o+s.n+16 > limit { // tab, ten digits, newline
			break
		}
		*(*[16]byte)(buf[o:]) = *(*[16]byte)(s.head)
		if s.n > 16 {
			for k := 16; k < s.n; k += 16 {
				*(*[16]byte)(buf[o+k:]) = *(*[16]byte)(s.head[k:])
			}
		}
		o += s.n
		buf[o-1] = s.last
		if tails != nil {
			tl = append(tl, uint16(o))
		}
		if uint32(v) < numTail {
			t := &tailTab[uint32(v)]
			*(*[8]byte)(buf[o:]) = *t
			o += int(t[7])
		} else {
			b := append(buf[:o], '\t')
			b = strconv.AppendInt(b, int64(v), 10)
			o = len(append(b, '\n'))
		}
		if s.last != '9' {
			s.last++
			s.pos++
		} else {
			s.next()
		}
	}
	if tails != nil {
		*tails = tl
	}
	return buf[:o], i
}

// skip moves past the leading zeros of d.
func (s *siteText) skip(d []int32) {
	n := 1
	for n < len(d) && d[n] == 0 {
		n++
	}
	if n < 32 {
		for ; n > 0; n-- {
			s.next()
		}
		return
	}
	s.set(s.pos + int64(n))
}

// appendSites appends the lines as plain text.
func appendSites(dst []byte, name string, pos int64, d []int32, zeros bool) []byte {
	var s siteText
	s.init(name, pos)
	const chunk = 4096
	for len(d) > 0 {
		c := d[:min(chunk, len(d))]
		need := len(dst) + len(c)*(len(name)+20+12+3) + 64
		if cap(dst) < need {
			nd := make([]byte, len(dst), max(need, 2*cap(dst)))
			copy(nd, dst)
			dst = nd
		}
		dst, _ = s.lines(dst, c, zeros, cap(dst)-64, nil)
		d = d[len(c):]
	}
	return dst
}

// siteZip writes per-base text as BGZF blocks.
type siteZip struct {
	deflater
	txt   []byte
	tails []uint16
	seen  [1 << 12]uint16 // by depth: 1 + number of the last line with it in this block
	line  siteText
}

// add appends the lines as compressed BGZF blocks, each a whole number of
// lines.
func (z *siteZip) add(dst []byte, name string, pos int64, d []int32, zeros bool) []byte {
	if len(name) > 200 {
		return appendBGZF(dst, appendSites(nil, name, pos, d, zeros), 1)
	}
	if z.txt == nil {
		z.txt = make([]byte, 0, bgzfMaxData+64)
	}
	if dst == nil {
		dst = make([]byte, 0, 2*len(d)+bgzfMaxBlock)
	}
	z.line.init(name, pos)
	for len(d) > 0 {
		n0, high := z.line.n, z.line.pos/1e8
		var n int
		z.txt, n = z.line.lines(z.txt[:0], d, zeros, bgzfMaxData, &z.tails)
		if len(z.txt) > 0 {
			if n0 >= 8 && z.line.n == n0 && z.line.pos/1e8 == high {
				z.sequences(d[:n], zeros, n0)
			} else { // the lines do not all look alike
				z.match(z.txt)
			}
			dst = z.block(dst, z.txt)
		}
		d = d[n:]
	}
	return dst
}

// sequences finds the matches of the block of lines in z.txt, whose depths
// are d. All lines begin with n bytes of name, tab and position, 8 or more,
// that differ only in the last 8.
//
// Line i ends with its depth, "\t<depth>\n". An earlier line j of the same
// depth has the same end, and after it, line j+1 has the same beginning as
// line i+1, up to the first digit that differs. That is one match, and then
// one sequence for every line.
func (z *siteZip) sequences(d []int32, zeros bool, n int) {
	z.reset()
	clear(z.seen[:])
	b, tails := z.txt, z.tails
	if cap(z.seq) < len(tails) {
		z.seq = make([]uint64, 0, 2*len(tails))
	}
	seq := z.seq[:len(tails)]
	ns := 0
	// where the digits of lines i and j, i > j, differ: bytes before the depth
	differ := func(ti, tj int) int {
		x := binary.LittleEndian.Uint64(b[ti-8:]) ^ binary.LittleEndian.Uint64(b[tj-8:])
		return 8 - bits.TrailingZeros64(x)>>3
	}
	k, e := 0, 0 // number of the line; the text before e has its sequence
	for _, v := range d {
		if v == 0 && !zeros {
			continue
		}
		if k+1 >= len(tails) {
			break // the last line: literals
		}
		t, next := int(tails[k]), int(tails[k+1])
		k++
		if uint32(v) < uint32(len(z.seen)) {
			j := int(z.seen[v])
			z.seen[v] = uint16(k)
			if j > 0 {
				if s := int(tails[j-1]); t-s <= window {
					at := next - differ(next, int(tails[j]))
					// z.deflater.add, in place
					z.litF[b[e]]++
					for i := e + 1; i < t; i++ {
						z.litF[b[i]]++
					}
					l, dist := uint8(at-t-3), t-s
					ds := distSymbol(dist)
					z.litF[257+int(lenSym[l])]++
					z.distF[ds]++
					seq[ns] = uint64(e) | uint64(t-e)<<16 | uint64(l)<<32 | uint64(ds)<<40 | uint64(uint32(dist)-uint32(distBase[ds]))<<45
					ns++
					e = at
					continue
				}
			}
		}
		// A new depth: line i+1 begins like line i.
		from := next - n
		at := next - differ(next, t)
		if at-from >= 3 {
			z.seq = seq[:ns]
			z.deflater.add(b, e, from, at-from, next-t)
			ns++
			e = at
		}
	}
	z.seq = seq[:ns]
	z.finish(b, e)
}

// block appends raw data with the sequences found last as a BGZF block.
func (d *deflater) block(dst, raw []byte) []byte {
	start := len(dst)
	dst = append(dst, 0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 'B', 'C', 0x02, 0, 0, 0)
	dst = d.encode(dst, raw)
	dst = binary.LittleEndian.AppendUint32(dst, checksum(raw))
	dst = binary.LittleEndian.AppendUint32(dst, uint32(len(raw)))
	binary.LittleEndian.PutUint16(dst[start+16:], uint16(len(dst)-start-1))
	return dst
}
