package main

// A decoder for .xz data (LZMA2), which CRAM files may use for some of their
// blocks and the Go library does not have. Written from the format
// descriptions (tukaani.org/xz/xz-file-format.txt, the LZMA specification of
// the LZMA SDK).

import (
	"bytes"
	"compress/gzip"
	"encoding/binary"
	"errors"
	"hash/crc32"
	"hash/crc64"
	"io"
)

var errXZ = errors.New("xz 数据损坏")

// gunzipTo decompresses gzip data of a known size.
func gunzipTo(out, in []byte) error {
	z, err := gzip.NewReader(bytes.NewReader(in))
	if err != nil {
		return err
	}
	if _, err := io.ReadFull(z, out); err != nil {
		return err
	}
	var one [1]byte
	if k, err := z.Read(one[:]); k > 0 || err != nil && err != io.EOF { // also checks the CRC
		return errCramData
	}
	return nil
}

// gzipBody returns the DEFLATE data of a gzip member and its CRC-32, or
// nothing if it is not of the usual form or not of the given size.
func gzipBody(in []byte, n int) (body []byte, crc uint32, ok bool) {
	if len(in) < 18 || in[0] != 0x1f || in[1] != 0x8b || in[2] != 8 || in[3] > 31 {
		return
	}
	p := 10
	if in[3]&4 != 0 { // extra field
		p += 2 + int(le16(in[10:]))
	}
	for f := in[3] >> 3 & 3; f != 0; f &= f - 1 { // name, comment
		if p >= len(in) {
			return
		}
		i := bytes.IndexByte(in[p:], 0)
		if i < 0 {
			return
		}
		p += i + 1
	}
	if in[3]&2 != 0 {
		p += 2
	}
	if e := len(in) - 8; p < e && le32(in[e+4:]) == uint32(n) {
		return in[p:e:e], le32(in[e:]), true
	}
	return
}

var crc64Table = crc64.MakeTable(crc64.ECMA)

// unxz decompresses an .xz file into buf, which has the size of the data.
func unxz(in, buf []byte) ([]byte, error) {
	out, n := buf[:0], len(buf)
	for len(in) > 0 {
		if len(in) < 12 || !bytes.Equal(in[:6], []byte{0xfd, '7', 'z', 'X', 'Z', 0}) || in[6] != 0 || crc32.ChecksumIEEE(in[6:8]) != binary.LittleEndian.Uint32(in[8:]) {
			return nil, errXZ
		}
		check := in[7] & 15
		checkLen := [16]int{0, 4, 4, 4, 8, 8, 8, 16, 16, 16, 32, 32, 32, 64, 64, 64}[check]
		p := 12
		blocks := 0
		for {
			if p >= len(in) {
				return nil, errXZ
			}
			if in[p] == 0 { // index
				break
			}
			hl := (int(in[p]) + 1) * 4
			if p+hl > len(in) || crc32.ChecksumIEEE(in[p:p+hl-4]) != binary.LittleEndian.Uint32(in[p+hl-4:]) {
				return nil, errXZ
			}
			h := &xzInt{b: in[p+1 : p+hl-4]}
			flags := h.u8()
			if flags&3 != 0 { // more than one filter
				return nil, errors.New("不支持的 xz 过滤器")
			}
			if flags&0x40 != 0 {
				h.vli()
			}
			if flags&0x80 != 0 {
				h.vli()
			}
			id, pl := h.vli(), h.vli()
			if id != 0x21 || pl != 1 || h.bad {
				return nil, errors.New("不支持的 xz 过滤器")
			}
			start := p
			p += hl
			from := len(out)
			var used int
			var err error
			if out, used, err = lzma2(out, in[p:], n); err != nil {
				return nil, err
			}
			p += used
			for ; (p-start)%4 != 0; p++ {
				if p >= len(in) || in[p] != 0 {
					return nil, errXZ
				}
			}
			if p+checkLen > len(in) {
				return nil, errXZ
			}
			switch check {
			case 1:
				if crc32.ChecksumIEEE(out[from:]) != binary.LittleEndian.Uint32(in[p:]) {
					return nil, errXZ
				}
			case 4:
				if crc64.Checksum(out[from:], crc64Table) != binary.LittleEndian.Uint64(in[p:]) {
					return nil, errXZ
				}
			}
			p += checkLen
			blocks++
		}
		// index and footer
		start := p
		h := &xzInt{b: in, p: p + 1}
		if h.vli() != uint64(blocks) {
			return nil, errXZ
		}
		for i := 0; i < 2*blocks; i++ {
			h.vli()
		}
		p = h.p
		for (p-start)%4 != 0 {
			p++
		}
		if h.bad || p+16 > len(in) || in[p+14] != 'Y' || in[p+15] != 'Z' {
			return nil, errXZ
		}
		p += 16
		for p+4 <= len(in) && in[p] == 0 { // stream padding
			p += 4
		}
		in = in[p:]
	}
	return out, nil
}

type xzInt struct {
	b   []byte
	p   int
	bad bool
}

func (r *xzInt) u8() byte {
	if r.p >= len(r.b) {
		r.bad = true
		return 0
	}
	r.p++
	return r.b[r.p-1]
}

func (r *xzInt) vli() (v uint64) {
	for i := uint(0); i < 63; i += 7 {
		b := r.u8()
		v |= uint64(b&0x7f) << i
		if b < 0x80 {
			return v
		}
	}
	r.bad = true
	return 0
}

// lzma2 decodes the chunks of one block and appends the data to out; limit
// is the largest allowed len(out). used is the number of input bytes.
func lzma2(out, in []byte, limit int) (res []byte, used int, err error) {
	var d lzmaDec
	base := len(out) // start of the dictionary
	p := 0
	ready := false
	for {
		if p >= len(in) {
			return nil, 0, errXZ
		}
		c := in[p]
		switch {
		case c == 0:
			return out, p + 1, nil
		case c == 1 || c == 2: // uncompressed
			if p+3 > len(in) {
				return nil, 0, errXZ
			}
			n := (int(in[p+1])<<8 | int(in[p+2])) + 1
			p += 3
			if p+n > len(in) || len(out)+n > limit {
				return nil, 0, errXZ
			}
			if c == 1 {
				base = len(out)
			}
			out = append(out, in[p:p+n]...)
			p += n
		case c < 0x80:
			return nil, 0, errXZ
		default:
			if p+6 > len(in) {
				return nil, 0, errXZ
			}
			un := (int(c&0x1f)<<16 | int(in[p+1])<<8 | int(in[p+2])) + 1
			cn := (int(in[p+3])<<8 | int(in[p+4])) + 1
			p += 5
			mode := c >> 5 & 3
			if mode == 3 {
				base = len(out)
			}
			if mode >= 2 {
				x := int(in[p])
				p++
				if x >= 9*5*5 {
					return nil, 0, errXZ
				}
				d.lc, d.lp, d.pb = uint(x%9), uint(x/9%5), uint(x/45)
				if d.lc+d.lp > 4 {
					return nil, 0, errXZ
				}
				ready = true
			}
			if !ready || p+cn > len(in) || len(out)+un > limit {
				return nil, 0, errXZ
			}
			if mode >= 1 {
				d.reset()
			}
			if out, err = d.decode(out, base, in[p:p+cn], un); err != nil {
				return nil, 0, err
			}
			p += cn
		}
	}
}

const (
	lzStates  = 12
	probInit  = 1 << 10
	posStates = 16
)

type lzmaLen struct {
	choice, choice2 uint16
	low, mid        [posStates][8]uint16
	high            [256]uint16
}

type lzmaDec struct {
	lc, lp, pb uint
	lit        []uint16
	isMatch    [lzStates][posStates]uint16
	isRep      [lzStates]uint16
	isRepG0    [lzStates]uint16
	isRepG1    [lzStates]uint16
	isRepG2    [lzStates]uint16
	isRep0Long [lzStates][posStates]uint16
	posSlot    [4][64]uint16
	posDec     [115]uint16
	align      [16]uint16
	length     lzmaLen
	repLen     lzmaLen
	state      int
	rep        [4]int

	// range decoder
	in        []byte
	p         int
	rng, code uint32
	bad       bool
}

func initProbs(p []uint16) {
	for i := range p {
		p[i] = probInit
	}
}

func (l *lzmaLen) reset() {
	l.choice, l.choice2 = probInit, probInit
	for i := range l.low {
		initProbs(l.low[i][:])
		initProbs(l.mid[i][:])
	}
	initProbs(l.high[:])
}

func (d *lzmaDec) reset() {
	n := 0x300 << (d.lc + d.lp)
	if cap(d.lit) < n {
		d.lit = make([]uint16, n)
	}
	d.lit = d.lit[:n]
	initProbs(d.lit)
	for i := range d.isMatch {
		initProbs(d.isMatch[i][:])
		initProbs(d.isRep0Long[i][:])
	}
	initProbs(d.isRep[:])
	initProbs(d.isRepG0[:])
	initProbs(d.isRepG1[:])
	initProbs(d.isRepG2[:])
	for i := range d.posSlot {
		initProbs(d.posSlot[i][:])
	}
	initProbs(d.posDec[:])
	initProbs(d.align[:])
	d.length.reset()
	d.repLen.reset()
	d.state = 0
	d.rep = [4]int{}
}

func (d *lzmaDec) norm() {
	if d.rng < 1<<24 {
		d.rng <<= 8
		b := byte(0)
		if d.p < len(d.in) {
			b = d.in[d.p]
		} else {
			d.bad = true
		}
		d.p++
		d.code = d.code<<8 | uint32(b)
	}
}

func (d *lzmaDec) bit(p *uint16) int {
	d.norm()
	bound := d.rng >> 11 * uint32(*p)
	if d.code < bound {
		d.rng = bound
		*p += (1<<11 - *p) >> 5
		return 0
	}
	d.rng -= bound
	d.code -= bound
	*p -= *p >> 5
	return 1
}

func (d *lzmaDec) direct(n uint) int {
	v := 0
	for ; n > 0; n-- {
		d.norm()
		d.rng >>= 1
		d.code -= d.rng
		t := 0 - d.code>>31
		d.code += d.rng & t
		v = v<<1 + int(t+1)
	}
	return v
}

func (d *lzmaDec) tree(p []uint16, bits uint) int {
	m := 1
	for i := uint(0); i < bits; i++ {
		m = m<<1 | d.bit(&p[m])
	}
	return m - 1<<bits
}

func (d *lzmaDec) reverse(p []uint16, bits uint) int {
	m, v := 1, 0
	for i := uint(0); i < bits; i++ {
		b := d.bit(&p[m])
		m = m<<1 | b
		v |= b << i
	}
	return v
}

func (d *lzmaDec) lenOf(l *lzmaLen, ps int) int {
	if d.bit(&l.choice) == 0 {
		return 2 + d.tree(l.low[ps][:], 3)
	}
	if d.bit(&l.choice2) == 0 {
		return 10 + d.tree(l.mid[ps][:], 3)
	}
	return 18 + d.tree(l.high[:], 8)
}

// decode appends n bytes of one LZMA chunk to out. The dictionary is
// out[base:].
func (d *lzmaDec) decode(out []byte, base int, in []byte, n int) ([]byte, error) {
	if len(in) < 5 || in[0] != 0 {
		return nil, errXZ
	}
	d.in, d.p = in, 5
	d.rng, d.code, d.bad = 0xffffffff, binary.BigEndian.Uint32(in[1:]), false
	end := len(out) + n
	for len(out) < end {
		pos := len(out) - base
		ps := pos & (1<<d.pb - 1)
		if d.bit(&d.isMatch[d.state][ps]) == 0 {
			prev := 0
			if pos > 0 {
				prev = int(out[len(out)-1])
			}
			p := d.lit[0x300*((pos&(1<<d.lp-1))<<d.lc+prev>>(8-d.lc)):]
			sym := 1
			if d.state >= 7 {
				if d.rep[0] >= pos {
					return nil, errXZ
				}
				mb := int(out[len(out)-1-d.rep[0]])
				for sym < 0x100 {
					b := mb >> 7 & 1
					mb <<= 1
					x := d.bit(&p[(1+b)<<8+sym])
					sym = sym<<1 | x
					if x != b {
						break
					}
				}
			}
			for sym < 0x100 {
				sym = sym<<1 | d.bit(&p[sym])
			}
			out = append(out, byte(sym))
			switch {
			case d.state < 4:
				d.state = 0
			case d.state < 10:
				d.state -= 3
			default:
				d.state -= 6
			}
			continue
		}
		var l int
		if d.bit(&d.isRep[d.state]) == 0 {
			l = d.lenOf(&d.length, ps)
			d.rep[3], d.rep[2], d.rep[1] = d.rep[2], d.rep[1], d.rep[0]
			slot := d.tree(d.posSlot[min(l-2, 3)][:], 6)
			dist := slot
			if slot >= 4 {
				k := uint(slot>>1 - 1)
				dist = (2 | slot&1) << k
				if slot < 14 {
					dist += d.reverse(d.posDec[dist-slot:], k)
				} else {
					dist += d.direct(k-4) << 4
					dist += d.reverse(d.align[:], 4)
				}
			}
			d.rep[0] = dist
			if d.state < 7 {
				d.state = 7
			} else {
				d.state = 10
			}
		} else {
			if d.bit(&d.isRepG0[d.state]) == 0 {
				if d.bit(&d.isRep0Long[d.state][ps]) == 0 {
					if d.rep[0] >= pos {
						return nil, errXZ
					}
					out = append(out, out[len(out)-1-d.rep[0]])
					if d.state < 7 {
						d.state = 9
					} else {
						d.state = 11
					}
					continue
				}
			} else {
				var x int
				if d.bit(&d.isRepG1[d.state]) == 0 {
					x = d.rep[1]
				} else {
					if d.bit(&d.isRepG2[d.state]) == 0 {
						x = d.rep[2]
					} else {
						x = d.rep[3]
						d.rep[3] = d.rep[2]
					}
					d.rep[2] = d.rep[1]
				}
				d.rep[1] = d.rep[0]
				d.rep[0] = x
			}
			l = d.lenOf(&d.repLen, ps)
			if d.state < 7 {
				d.state = 8
			} else {
				d.state = 11
			}
		}
		if d.rep[0] >= pos || len(out)+l > end || d.bad {
			return nil, errXZ
		}
		from := len(out) - 1 - d.rep[0]
		for i := 0; i < l; i++ {
			out = append(out, out[from+i])
		}
	}
	d.norm()
	if d.bad && d.p > len(d.in)+1 {
		return nil, errXZ
	}
	return out, nil
}
