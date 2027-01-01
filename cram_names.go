package main

import "bytes"

// The name tokeniser of CRAM 3.1. A name is a list of tokens, each of which
// has the number of its place in the name; the tokens at one place are kept
// together in streams of their own. A token is given as it is, or as the
// same as (or a little more than) the one at that place of an earlier name.
//
// The text of a name is made only when somebody asks for it: counting
// overlapping mates once needs the names of those that do overlap, and to
// write the numbers of all others would take longer than all the rest.

const (
	tokType = iota
	tokString
	tokChar
	tokDigits0
	tokDZLen
	tokDup
	tokDiff
	tokDigits
	tokDelta
	tokDelta0
	tokMatch
	tokNop
	tokEnd
	tokStreams
)

// tokVal is a decoded token.
type tokVal struct {
	n     uint32 // the number, the character, or where the string begins in its stream
	len   uint16 // of the string
	kind  uint8  // tokDigits, tokChar, tokString or tokNop
	width uint8  // of a number, with zeros in front
}

// tokCol holds the streams of the tokens at one place of the names.
type tokCol [tokStreams]crBuf

// tokNames are decoded names.
type tokNames struct {
	cols  []tokCol
	toks  []tokVal
	names [][2]uint32 // the tokens of each
}

// tok3 returns the names, each followed by a zero byte.
func (m *codecMem) tok3(in []byte, size int) ([]byte, error) {
	t := &m.names[1]
	if err := t.decode(m, in, size); err != nil {
		return nil, err
	}
	out := m.bytes(size)[:0]
	for i := range t.names {
		out = append(t.appendName(out, i), 0)
		if len(out) > size {
			return nil, errCramData
		}
	}
	return out, nil
}

// decode reads the tokens. They are valid until the memory m is reset.
func (n *tokNames) decode(m *codecMem, in []byte, size int) error {
	r := &crBuf{b: in}
	ulen, nn := int(r.u32()), int(r.u32())
	useArith := r.u8() != 0
	if r.bad || ulen != size || nn < 0 || nn > ulen {
		return errCramData
	}
	if n.cols == nil {
		n.cols = make([]tokCol, 128)
	}
	var have [128]uint16 // streams that are there
	cols, t := n.cols[:128], -1
	for r.p < len(r.b) {
		tt := r.u8()
		typ := tt & 63
		if typ > tokEnd {
			return errCramData
		}
		if tt&128 != 0 {
			if t++; t >= 128 {
				return errCramData
			}
			cols[t], have[t] = tokCol{}, 0
			if typ != tokType { // every name matches the one before, apart from the first
				b := m.bytes(nn)
				for i := range b {
					b[i] = tokMatch
				}
				if nn > 0 {
					b[0] = typ
				}
				cols[t][tokType] = crBuf{b: b}
				have[t] |= 1 << tokType
			}
		}
		if t < 0 {
			return errCramData
		}
		if tt&64 != 0 {
			p, y := int(r.u8()), r.u8()
			if p > t || y > tokEnd || have[p]>>y&1 == 0 {
				return errCramData
			}
			cols[t][typ] = crBuf{b: cols[p][y].b}
			have[t] |= 1 << typ
			continue
		}
		c := r.take(r.uint7())
		if r.bad {
			return errCramData
		}
		var u []byte
		var err error
		if useArith {
			u, err = m.arith(&crBuf{b: c}, 0)
		} else {
			u, err = m.ransNx16(&crBuf{b: c}, 0)
		}
		if err != nil {
			return err
		}
		cols[t][typ] = crBuf{b: u}
		have[t] |= 1 << typ
	}
	cols = cols[:t+1]
	if len(cols) == 0 {
		return errCramData
	}
	if cap(n.names) < nn {
		n.names = make([][2]uint32, 0, nn+nn/4)
	}
	names, toks := n.names[:0], n.toks[:0]
	defer func() { n.names, n.toks = names, toks }()
	c0 := &cols[0]
	for i := 0; i < nn; i++ {
		typ := c0[tokType].u8()
		if typ != tokDup && typ != tokDiff {
			return errCramData
		}
		dist := int(c0[typ].u32())
		if c0[typ].bad || dist > i || typ == tokDup && dist == 0 {
			return errCramData
		}
		var p0, p1 uint32 // the tokens left of the earlier name
		if dist > 0 {
			p := names[i-dist]
			p0, p1 = p[0], p[1]
		}
		if typ == tokDup {
			names = append(names, [2]uint32{p0, p1})
			continue
		}
		k := len(toks)
		if k > 4*ulen+1024 { // no writer needs so many
			return errCramData
		}
		for t := 1; ; t++ {
			if t >= len(cols) {
				return errCramData
			}
			c := &cols[t]
			y := &c[tokType]
			if y.p >= len(y.b) {
				return errCramData
			}
			typ := y.b[y.p]
			y.p++
			if typ == tokEnd {
				break
			}
			var v tokVal
			switch typ {
			case tokMatch:
				if p0 >= p1 {
					return errCramData
				}
				v = toks[p0]
			case tokChar:
				v = tokVal{kind: tokChar, n: uint32(c[tokChar].u8())}
			case tokString:
				b := &c[tokString]
				j := bytes.IndexByte(b.b[b.p:], 0)
				if j < 0 || j > 0xffff {
					return errCramData
				}
				v = tokVal{kind: tokString, n: uint32(b.p), len: uint16(j)}
				b.p += j + 1
			case tokDigits:
				v = tokVal{kind: tokDigits, n: c[tokDigits].u32()}
			case tokDigits0:
				v = tokVal{kind: tokDigits, n: c[tokDigits0].u32(), width: c[tokDZLen].u8()}
			case tokDelta, tokDelta0:
				if p0 >= p1 {
					return errCramData
				}
				v = tokVal{kind: tokDigits, n: toks[p0].n + uint32(c[typ].u8())}
				if typ == tokDelta0 {
					v.width = toks[p0].width
				}
			case tokNop:
				v.kind = tokNop
			default:
				return errCramData
			}
			toks = append(toks, v)
			p0++
		}
		names = append(names, [2]uint32{uint32(k), uint32(len(toks))})
	}
	for t := range cols {
		for i := range cols[t] {
			if cols[t][i].bad {
				return errCramData
			}
		}
	}
	return nil
}

// appendName appends the text of name i.
func (n *tokNames) appendName(b []byte, i int) []byte {
	r := n.names[i]
	for k, v := range n.toks[r[0]:r[1]] {
		switch v.kind {
		case tokChar:
			b = append(b, byte(v.n))
		case tokString:
			b = append(b, n.cols[k+1][tokString].b[v.n:v.n+uint32(v.len)]...)
		case tokDigits:
			var t [24]byte
			d := putDec(t[:], uint64(v.n))
			for ; int(v.width) > d; v.width-- {
				b = append(b, '0')
			}
			b = append(b, t[:d]...)
		}
	}
	return b
}
