package main

// Block compression methods of CRAM 3.0 and 3.1 (hts-specs, CRAMcodecs):
// rANS 4x8, rANS Nx16, the adaptive arithmetic coder, the fqzcomp quality
// codec and the name tokeniser. Decoders only.

import (
	"bytes"
	"compress/bzip2"
	"encoding/binary"
	"errors"
	"io"
	"strconv"
	"unsafe"
)

var errCramData = errors.New("CRAM 数据块损坏")

// crBuf reads the integer encodings of CRAM from a buffer. Reading past the
// end gives zeros and sets bad; callers check it once at the end.
type crBuf struct {
	b   []byte
	p   int
	bad bool
}

func (r *crBuf) u8() byte {
	if r.p >= len(r.b) {
		r.bad = true
		return 0
	}
	v := r.b[r.p]
	r.p++
	return v
}

func (r *crBuf) take(n int) []byte {
	if n < 0 || n > len(r.b)-r.p {
		r.bad = true
		return nil
	}
	v := r.b[r.p : r.p+n : r.p+n]
	r.p += n
	return v
}

func (r *crBuf) u32() uint32 {
	if b := r.take(4); b != nil {
		return binary.LittleEndian.Uint32(b)
	}
	return 0
}

// itf8 and ltf8 are the variable-length integers of CRAM 2 and 3.
func (r *crBuf) itf8() int32 {
	b := r.u8()
	switch {
	case b < 0x80:
		return int32(b)
	case b < 0xc0:
		return int32(b&0x3f)<<8 | int32(r.u8())
	case b < 0xe0:
		v := int32(b&0x1f) << 16
		v |= int32(r.u8()) << 8
		return v | int32(r.u8())
	case b < 0xf0:
		v := int32(b&0x0f) << 24
		v |= int32(r.u8()) << 16
		v |= int32(r.u8()) << 8
		return v | int32(r.u8())
	}
	v := uint32(b&0x0f) << 28
	v |= uint32(r.u8()) << 20
	v |= uint32(r.u8()) << 12
	v |= uint32(r.u8()) << 4
	return int32(v | uint32(r.u8())&0x0f)
}

func (r *crBuf) ltf8() int64 {
	b := r.u8()
	n := 0 // bytes that follow
	for m := byte(0x80); m != 0 && b&m != 0; m >>= 1 {
		n++
	}
	v := uint64(0)
	if n < 7 {
		v = uint64(b & (0xff >> (n + 1)))
	}
	for i := 0; i < n; i++ {
		v = v<<8 | uint64(r.u8())
	}
	return int64(v)
}

// uint7 is the variable-length integer of the 3.1 codecs: 7 bits a byte,
// most significant first.
func (r *crBuf) uint7() int {
	v := 0
	for i := 0; i < 5; i++ {
		b := r.u8()
		v = v<<7 | int(b&0x7f)
		if b < 0x80 {
			return v
		}
	}
	r.bad = true
	return 0
}

// maxCramBlock bounds the size of an uncompressed block.
const maxCramBlock = 1 << 30

// codecMem is the memory of the decoders, used again for every slice. What
// the decoders return stays valid until reset.
type codecMem struct {
	buf    []byte // the current piece
	n      int    // used of it
	more   [][]byte
	sum    int
	tab    []uint32
	tab8   []table8 // order 1 of 4x8
	models []uint32
	names  [2]tokNames // of the block of read names, and of any other
	z      inflater
	jobs   []infJob
	rans   ransWork
}

// reset gives all memory free.
func (m *codecMem) reset() {
	if len(m.more) > 0 { // next time one piece is enough
		m.buf = make([]byte, m.sum+m.sum/4+window)
		m.more = nil
	}
	m.n, m.sum = 0, 0
}

// bytes returns n bytes with any content. The memory before them can be read
// (see infJob).
func (m *codecMem) bytes(n int) []byte {
	if m.n == 0 {
		m.n = window
	}
	if m.n+n > len(m.buf) {
		m.more = append(m.more, m.buf)
		m.buf = make([]byte, max(window+n, 1<<20))
		m.n = window
	}
	a := m.n
	m.n += (n + 7) &^ 7
	m.sum += n + 8
	return m.buf[a : a+n : a+n]
}

// tables returns k decoding tables with any content.
func (m *codecMem) tables(k int) []uint32 {
	if len(m.tab) < k<<12 {
		m.tab = make([]uint32, k<<12)
	}
	return m.tab[:k<<12]
}

// inflate undoes a compression method; n is the uncompressed size.
func (m *codecMem) inflate(method byte, in []byte, n int) (out []byte, err error) {
	if n < 0 || n > maxCramBlock {
		return nil, errCramData
	}
	if n == 0 && method != 0 {
		return nil, nil
	}
	defer func() { // damaged data must never crash the program
		if x := recover(); x != nil {
			out, err = nil, errCramData
		}
	}()
	switch method {
	case 0:
		out = in
	case 1:
		out = m.bytes(n)
		err = gunzipTo(out, in)
	case 2:
		out = m.bytes(n)
		_, err = io.ReadFull(bzip2.NewReader(bytes.NewReader(in)), out)
	case 3:
		out, err = unxz(in, m.bytes(n))
	case 4:
		out, err = m.rans4x8(in, n)
	case 5:
		out, err = m.ransNx16(&crBuf{b: in}, n)
	case 6:
		out, err = m.arith(&crBuf{b: in}, n)
	case 7:
		out, err = m.fqzcomp(in, n)
	case 8:
		out, err = m.tok3(in, n)
	default:
		return nil, errors.New("未知的 CRAM 压缩方法 " + strconv.Itoa(int(method)))
	}
	if err != nil {
		return nil, err
	}
	if len(out) != n {
		return nil, errCramData
	}
	return out, nil
}

// ------------------------------------------- rANS 4x8 (the loops: rans.go)

func fillBytes(b []byte, v byte) {
	for i := range b[:min(len(b), 16)] {
		b[i] = v
	}
	for n := 16; n < len(b); n *= 2 {
		copy(b[n:], b[:n])
	}
}

// readFreqs4x8 reads an order-0 table: symbols with run lengths, frequencies
// as ITF8, summing to at most 4096. put gets every symbol with its range; the
// rest of the 4096 comes last as symbol 0 with rest set.
func readFreqs4x8(r *crBuf, put func(sym byte, x, f int, rest bool)) error {
	sym, rle, x := r.u8(), 0, 0
	last := sym
	for {
		f := int(r.itf8())
		if f < 0 || x+f > 4096 || r.bad {
			return errCramData
		}
		put(sym, x, f, false)
		x += f
		if rle > 0 {
			rle--
			sym++
		} else {
			sym = r.u8()
			if int(sym) == int(last)+1 {
				rle = int(r.u8())
			}
		}
		last = sym
		if sym == 0 {
			put(0, x, 4096-x, true)
			return nil
		}
	}
}

// rans8 is a block of rANS 4x8 being decoded.
type rans8 struct {
	m     *codecMem
	order byte
	n     int
	in    []byte
	out   []byte
	run   ransRun
}

func (m *codecMem) rans4x8(in []byte, size int) ([]byte, error) {
	d, err := m.open4x8(in, size)
	if err != nil {
		return nil, err
	}
	return d.finish()
}

// pair4x8 decodes two blocks, each with its own memory. That takes less time
// than one after the other if they have the same order; otherwise, and if
// there is anything wrong with them, ok is false.
func pair4x8(m1 *codecMem, in1 []byte, n1 int, m2 *codecMem, in2 []byte, n2 int) (out1, out2 []byte, ok bool) {
	defer func() { // see inflate
		if recover() != nil {
			ok = false
		}
	}()
	if len(in1) == 0 || len(in2) == 0 || in1[0] != in2[0] || in1[0] > 1 || max(n1, n2) > maxCramBlock || !pairs8[in1[0]]() {
		return nil, nil, false
	}
	a, err1 := m1.open4x8(in1, n1)
	b, err2 := m2.open4x8(in2, n2)
	if err1 != nil || err2 != nil {
		return nil, nil, false
	}
	loop := rans8o0p
	if a.order == 1 {
		loop = rans8o1p
	}
	a.run.together(&b.run, loop)
	out1, err1 = a.finish()
	out2, err2 = b.finish()
	return out1, out2, err1 == nil && err2 == nil
}

// open4x8 reads the tables and the first states.
func (m *codecMem) open4x8(in []byte, size int) (*rans8, error) {
	if len(in) < 9 {
		return nil, errCramData
	}
	r := &crBuf{b: in}
	d := &rans8{m: m, order: r.u8(), in: in}
	r.u32()
	n := int(r.u32())
	if n != size || d.order > 1 {
		return nil, errCramData
	}
	d.n, d.out = n, m.bytes(n)
	w := &m.rans
	if d.order == 0 {
		tab := m.tables(1)
		if err := readFreqs4x8(r, func(sym byte, x, f int, rest bool) {
			if rest {
				clear(tab[x:])
			} else {
				fillSym(tab[x:x+f], sym)
			}
		}); err != nil {
			return nil, err
		}
		if !w.start(r, 4, ransLow8) {
			return nil, errCramData
		}
		d.run = w.begin(in, r.p, n/4, 8, tab, d.out)
		return d, nil
	}
	if err := m.contexts4x8(r); err != nil {
		return nil, err
	}
	if !w.start(r, 4, ransLow8) {
		return nil, errCramData
	}
	w.part = n / 4
	d.run = w.begin(in, r.p, n/4, 8, nil, d.out)
	w.base.tab = unsafe.Pointer(unsafe.SliceData(m.tab8))
	w.tab = uintptr(w.base.tab)
	return d, nil
}

// finish decodes what is left.
func (d *rans8) finish() ([]byte, error) {
	m, w, b, n, out := d.m, &d.m.rans, d.in, d.n, d.out
	if d.order == 0 {
		tab := m.tab[:4096]
		i, p := d.run.finish(w.b0)
		for i *= 4; i < n; i++ {
			x := w.x[i&3]
			e := tab[x&ransMask]
			out[i] = byte(e)
			x = (e>>20+1)*(x>>12) + e>>8&ransMask
			for x < ransLow8 && p < len(b) {
				x = x<<8 | uint32(b[p])
				p++
			}
			w.x[i&3] = x
		}
		return out, nil
	}
	q := n / 4
	i, p := d.run.finish(w.b1)
	step := func(j, to int) {
		x := w.x[j]
		t := &m.tab8[w.c[j]>>13]
		sym := t.sym[x&ransMask]
		out[to] = sym
		w.c[j] = uint32(sym) << 13
		x = t.next(sym, x)
		for x < ransLow8 && p < len(b) {
			x = x<<8 | uint32(b[p])
			p++
		}
		w.x[j] = x
	}
	for ; i < q; i++ {
		for j := 0; j < 4; j++ {
			step(j, i+j*q)
		}
	}
	for i = 4 * q; i < n; i++ {
		step(3, i)
	}
	return out, nil
}

// contexts4x8 reads the tables of order 1 into m.tab8.
func (m *codecMem) contexts4x8(r *crBuf) error {
	var have, seen [256]bool // contexts with a table; symbols that occur
	table := func(c int) *table8 {
		if k := c + 1; len(m.tab8) < k {
			t := make([]table8, min(max(k+k/2, 48), 256))
			copy(t, m.tab8)
			m.tab8 = t
		}
		t := &m.tab8[c]
		t.fc[0] = 1 << 16 // what is not used counts as symbol 0
		return t
	}
	ctx, rle := r.u8(), 0
	last := ctx
	for {
		t := table(int(ctx))
		if err := readFreqs4x8(r, func(sym byte, x, f int, rest bool) {
			fillBytes(t.sym[x:x+f], sym)
			if f > 0 && !rest {
				t.fc[sym] = uint32(f)<<16 | uint32(x)
				seen[sym] = true
			}
		}); err != nil {
			return err
		}
		have[ctx] = true
		if rle > 0 {
			rle--
			ctx++
		} else {
			ctx = r.u8()
			if int(ctx) == int(last)+1 {
				rle = int(r.u8())
			}
		}
		last = ctx
		if ctx == 0 {
			break
		}
	}
	for c := range seen {
		if !have[c] && (seen[c] || c == 0) { // nothing follows it
			clear(table(c).sym[:])
		}
	}
	return nil
}

// ------------------------------------------------------------- rANS Nx16

const (
	nxOrder  = 1
	nxExt    = 4 // arithmetic coder: external (bzip2)
	nxN32    = 4 // rANS: 32 states
	nxStripe = 8
	nxNoSize = 16
	nxCat    = 32
	nxRLE    = 64
	nxPack   = 128
)

func readAlphabet(r *crBuf) []byte {
	var a []byte
	s, rle := r.u8(), 0
	last := s
	for {
		a = append(a, s)
		if rle > 0 {
			rle--
			s++
		} else {
			s = r.u8()
			if int(s) == int(last)+1 { // 0 after 255 ends the list
				rle = int(r.u8())
			}
		}
		last = s
		if s == 0 || r.bad || len(a) > 256 {
			return a
		}
	}
}

// fillRans makes the decoding table of frequencies that are scaled up to
// 1<<bits.
func fillRans(tab []uint32, syms []byte, f []uint32, bits uint) error {
	tot := uint32(0)
	for _, x := range f {
		tot += x
	}
	if tot == 0 {
		clear(tab)
		return nil
	}
	if tot > 1<<bits {
		return errCramData
	}
	shift := uint(0)
	for tot<<shift < 1<<bits {
		shift++
	}
	if tot<<shift != 1<<bits {
		return errCramData
	}
	x := 0
	for i, v := range f {
		if v > 0 {
			k := int(v << shift)
			fillSym(tab[x:x+k], syms[i])
			x += k
		}
	}
	return nil
}

func (m *codecMem) ransNx16Order0(r *crBuf, n, N int) ([]byte, error) {
	if n < 0 || n > maxCramBlock {
		return nil, errCramData
	}
	syms := readAlphabet(r)
	var fr [256]uint32
	if len(syms) > 256 {
		return nil, errCramData
	}
	f := fr[:len(syms)]
	for i := range f {
		f[i] = uint32(r.uint7())
	}
	tab := m.tables(1)
	if err := fillRans(tab, syms, f, 12); err != nil {
		return nil, err
	}
	w := &m.rans
	if !w.start(r, N, ransLow) {
		return nil, errCramData
	}
	out := m.bytes(n)
	b := r.b
	i, p := w.run(b, r.p, n/N, 2*N, tab, out, func() { w.o0(N) })
	for i *= N; i < n; i++ {
		x := w.x[i&(N-1)]
		e := tab[x&ransMask]
		out[i] = byte(e)
		x = (e>>20+1)*(x>>12) + e>>8&ransMask
		if x < ransLow && p+1 < len(b) {
			x = x<<16 | uint32(b[p]) | uint32(b[p+1])<<8
			p += 2
		}
		w.x[i&(N-1)] = x
	}
	r.p = p
	return out, nil
}

func (m *codecMem) ransNx16Order1(r *crBuf, n, N int) ([]byte, error) {
	if n < 0 || n > maxCramBlock {
		return nil, errCramData
	}
	comp := r.u8()
	bits := uint(comp >> 4)
	if bits != 10 && bits != 12 {
		return nil, errCramData
	}
	src := r
	if comp&1 != 0 {
		usize, csize := r.uint7(), r.uint7()
		c := r.take(csize)
		if r.bad {
			return nil, errCramData
		}
		u, err := m.ransNx16Order0(&crBuf{b: c}, usize, 4)
		if err != nil {
			return nil, err
		}
		src = &crBuf{b: u}
	}
	syms := readAlphabet(src)
	if len(syms) > 256 {
		return nil, errCramData
	}
	top := 0
	for _, c := range syms {
		top = max(top, int(c))
	}
	all := m.tables(top + 1)
	clear(all[:1<<bits]) // nothing may follow 0, the symbol before the first
	var fr [256]uint32
	f := fr[:len(syms)]
	for _, c := range syms {
		run := 0
		for j := range syms {
			f[j] = 0
			if run > 0 {
				run--
				continue
			}
			if f[j] = uint32(src.uint7()); f[j] == 0 {
				run = int(src.u8())
			}
		}
		if err := fillRans(all[int(c)<<12:int(c)<<12+1<<bits], syms, f, bits); err != nil {
			return nil, err
		}
	}
	w := &m.rans
	if !w.start(r, N, ransLow) || src.bad {
		return nil, errCramData
	}
	out := m.bytes(n)
	b, q := r.b, n/N
	w.part, w.bits = q, bits
	i, p := w.run(b, r.p, q, 2*N, all, out, func() { w.o1(N) })
	step := func(j, to int) {
		x := w.x[j]
		e := all[w.c[j]|x&(1<<bits-1)]
		out[to] = byte(e)
		w.c[j] = e & 0xff << 12
		x = (e>>20+1)*(x>>bits) + e>>8&ransMask
		if x < ransLow && p+1 < len(b) {
			x = x<<16 | uint32(b[p]) | uint32(b[p+1])<<8
			p += 2
		}
		w.x[j] = x
	}
	for ; i < q; i++ {
		for j := 0; j < N; j++ {
			step(j, i+j*q)
		}
	}
	for i = q * N; i < n; i++ {
		step(N-1, i)
	}
	r.p = p
	return out, nil
}

func (m *codecMem) unstripe(r *crBuf, n int, sub func(*crBuf, int) ([]byte, error)) ([]byte, error) {
	N := int(r.u8())
	if N == 0 || n < 0 || n > maxCramBlock {
		return nil, errCramData
	}
	var cl [256]int
	for i := range cl[:N] {
		cl[i] = r.uint7()
	}
	out := m.bytes(n)
	var four [4][]byte
	for j, k := range cl[:N] {
		c := r.take(k)
		if r.bad {
			return nil, errCramData
		}
		k := n / N
		if n%N > j {
			k++
		}
		t, err := sub(&crBuf{b: c}, k)
		if err != nil {
			return nil, err
		}
		if len(t) != k {
			return nil, errCramData
		}
		if N == 4 {
			four[j] = t
			continue
		}
		i := j
		for _, x := range t {
			out[i] = x
			i += N
		}
	}
	if N == 4 { // the bytes of 32-bit numbers
		a, b, c, d := four[0], four[1], four[2], four[3]
		k := n / 4
		b, c, d = b[:k], c[:k], d[:k]
		for i, x := range a[:k] {
			binary.LittleEndian.PutUint32(out[4*i:], uint32(x)|uint32(b[i])<<8|uint32(c[i])<<16|uint32(d[i])<<24)
		}
		for j := range n & 3 {
			out[4*k+j] = four[j][k]
		}
	}
	return out, nil
}

// packing of a small alphabet into 1, 2 or 4 bits
type cramPack struct {
	p []byte
	n int // size before packing
}

func readPack(r *crBuf, n int) (cramPack, int, error) {
	k := int(r.u8())
	if k == 0 || k > 16 { // too many symbols: not packed, and they are not listed
		k = 0
	}
	p := append([]byte(nil), r.take(k)...)
	m := r.uint7()
	if r.bad || n > maxCramBlock {
		return cramPack{}, 0, errCramData
	}
	return cramPack{p, n}, m, nil
}

func (m *codecMem) unpack(k *cramPack, in []byte) ([]byte, error) {
	if len(k.p) == 0 {
		return in, nil
	}
	out := m.bytes(k.n)
	bits := uint(4)
	switch {
	case len(k.p) == 1:
		for i := range out {
			out[i] = k.p[0]
		}
		return out, nil
	case len(k.p) == 2:
		bits = 1
	case len(k.p) <= 4:
		bits = 2
	}
	per := 8 / int(bits)
	if len(in) < (k.n+per-1)/per {
		return nil, errCramData
	}
	var tab [16]byte
	copy(tab[:], k.p)
	mask := byte(1<<bits - 1)
	// a byte at a time by table
	var whole [256]uint64
	for v := range whole {
		x := byte(v)
		for j := 0; j < per; j++ {
			whole[v] |= uint64(tab[x&mask&15]) << (8 * j)
			x >>= bits
		}
	}
	i, k0 := 0, 0
	switch per {
	case 8:
		for ; i+8 <= len(out); i += 8 {
			binary.LittleEndian.PutUint64(out[i:], whole[in[k0]])
			k0++
		}
	case 4:
		for ; i+4 <= len(out); i += 4 {
			binary.LittleEndian.PutUint32(out[i:], uint32(whole[in[k0]]))
			k0++
		}
	case 2:
		for ; i+2 <= len(out); i += 2 {
			binary.LittleEndian.PutUint16(out[i:], uint16(whole[in[k0]]))
			k0++
		}
	}
	if i < len(out) {
		x := whole[in[k0]]
		for ; i < len(out); i++ {
			out[i] = byte(x)
			x >>= 8
		}
	}
	return out, nil
}

// ransNx16 decodes a stream; n is the uncompressed size if the stream does
// not store it.
func (m *codecMem) ransNx16(r *crBuf, n int) ([]byte, error) {
	flags := r.u8()
	if flags&nxNoSize == 0 {
		n = r.uint7()
	}
	if r.bad || n < 0 || n > maxCramBlock {
		return nil, errCramData
	}
	if flags&nxStripe != 0 {
		return m.unstripe(r, n, m.ransNx16)
	}
	N := 4
	if flags&nxN32 != 0 {
		N = 32
	}
	var pack cramPack
	var err error
	if flags&nxPack != 0 {
		if pack, n, err = readPack(r, n); err != nil {
			return nil, err
		}
	}
	var runs [256]bool
	var meta *crBuf
	rleLen := 0
	if flags&nxRLE != 0 {
		rleLen = n
		ml := r.uint7()
		n = r.uint7()
		var b []byte
		if ml&1 != 0 {
			b = r.take(ml / 2)
		} else {
			c := r.take(r.uint7())
			if r.bad {
				return nil, errCramData
			}
			if b, err = m.ransNx16Order0(&crBuf{b: c}, ml/2, N); err != nil {
				return nil, err
			}
		}
		meta = &crBuf{b: b}
		k := int(meta.u8())
		if k == 0 {
			k = 256
		}
		for i := 0; i < k; i++ {
			runs[meta.u8()] = true
		}
		if meta.bad {
			return nil, errCramData
		}
	}
	var data []byte
	switch {
	case r.bad || n > maxCramBlock:
		err = errCramData
	case flags&nxCat != 0:
		if data = r.take(n); r.bad {
			err = errCramData
		}
	case n == 0:
	case flags&nxOrder != 0:
		data, err = m.ransNx16Order1(r, n, N)
	default:
		data, err = m.ransNx16Order0(r, n, N)
	}
	if err != nil {
		return nil, err
	}
	if flags&nxRLE != 0 {
		out, o := m.bytes(rleLen), 0
		for _, s := range data {
			k := 1
			if runs[s] {
				k += meta.uint7()
			}
			if meta.bad || k > len(out)-o {
				return nil, errCramData
			}
			for e := o + k; o < e; o++ {
				out[o] = s
			}
		}
		data = out[:o]
	}
	if flags&nxPack != 0 {
		return m.unpack(&pack, data)
	}
	return data, nil
}

// ------------------------------------------------- adaptive arithmetic coder

type rangeDec struct {
	b         []byte
	p         int
	rng, code uint32
}

func newRangeDec(r *crBuf) *rangeDec {
	d := &rangeDec{b: r.b, p: r.p, rng: 0xffffffff}
	for i := 0; i < 5; i++ {
		d.code = d.code<<8 | uint32(r.u8())
	}
	d.p = r.p
	return d
}

// A model counts how often its symbols came: a row of the total and an entry
// for each symbol, count<<8 | symbol. Frequent ones move to the front.

// rows returns k models of n symbols one after the other (each n+1 long).
func (m *codecMem) rows(k, n int) []uint32 {
	z := k * (n + 1)
	if len(m.models) < z {
		m.models = make([]uint32, z)
	}
	a := m.models[:z]
	a[0] = uint32(n)
	for i := 0; i < n; i++ {
		a[i+1] = 1<<8 | uint32(i)
	}
	for i := n + 1; i < z; i *= 2 {
		copy(a[i:], a[:i])
	}
	return a
}

// newRow returns one model.
func newRow(n int) []uint32 { return new(codecMem).rows(1, n) }

func (d *rangeDec) sym(row []uint32) uint32 {
	tot := row[0]
	d.rng /= tot
	freq := d.code / d.rng
	x, acc := 1, uint32(0)
	e := row[1]
	for acc+e>>8 <= freq { // panics on damaged data, see inflate
		acc += e >> 8
		x++
		e = row[x]
	}
	d.code -= acc * d.rng
	d.rng *= e >> 8
	for d.rng < 1<<24 {
		d.rng <<= 8
		d.code <<= 8
		if d.p < len(d.b) {
			d.code |= uint32(d.b[d.p])
		}
		d.p++
	}
	e += 16 << 8
	row[x] = e
	tot += 16
	if tot > 1<<16-17 {
		tot = 0
		for i, v := range row[1:] {
			f := v >> 8
			f -= f >> 1
			row[i+1] = f<<8 | v&0xff
			tot += f
		}
		e = row[x]
	}
	row[0] = tot
	if x > 1 && e>>8 > row[x-1]>>8 {
		row[x], row[x-1] = row[x-1], e
	}
	return e & 0xff
}

func (m *codecMem) arith(r *crBuf, n int) ([]byte, error) {
	flags := r.u8()
	if flags&nxNoSize == 0 {
		n = r.uint7()
	}
	if r.bad || n < 0 || n > maxCramBlock {
		return nil, errCramData
	}
	if flags&nxStripe != 0 {
		return m.unstripe(r, n, m.arith)
	}
	var pack cramPack
	var err error
	if flags&nxPack != 0 {
		if pack, n, err = readPack(r, n); err != nil {
			return nil, err
		}
	}
	var data []byte
	switch {
	case flags&nxCat != 0:
		if data = r.take(n); r.bad {
			return nil, errCramData
		}
	case flags&nxExt != 0:
		data = m.bytes(n)
		if _, err := io.ReadFull(bzip2.NewReader(bytes.NewReader(r.b[r.p:])), data); err != nil {
			return nil, err
		}
	case n > 0:
		k := int(r.u8())
		if k == 0 {
			k = 256
		}
		ctx, w := 1, k+1
		if flags&nxOrder != 0 {
			ctx = k
		}
		lit := m.rows(ctx, k)
		data = m.bytes(n)
		if flags&nxRLE != 0 {
			run := new(codecMem).rows(258, 4)
			d := newRangeDec(r)
			last := 0
			for i := 0; i < n; {
				s := d.sym(lit[last*w : last*w+w])
				if ctx > 1 {
					last = int(s)
				}
				data[i] = byte(s)
				i++
				p := d.sym(run[s*5 : s*5+5])
				k := int(p)
				for c := 256; p == 3; c = 257 {
					p = d.sym(run[c*5 : c*5+5])
					k += int(p)
				}
				if i+k > n || d.p > len(d.b)+16 {
					return nil, errCramData
				}
				for ; k > 0; k-- {
					data[i] = byte(s)
					i++
				}
			}
		} else {
			d := newRangeDec(r)
			last := 0
			for i := range data {
				s := d.sym(lit[last*w : last*w+w])
				data[i] = byte(s)
				if ctx > 1 {
					last = int(s)
				}
				if i&1023 == 0 && d.p > len(d.b)+16 {
					return nil, errCramData
				}
			}
		}
	}
	if flags&nxPack != 0 {
		return m.unpack(&pack, data)
	}
	return data, nil
}

// -------------------------------------------------------------- fqzcomp

type fqzParam struct {
	context                               uint32
	flags                                 uint8
	maxSym                                int
	qbits, qshift, qloc, sloc, ploc, dloc uint
	qmap                                  []byte
	qtab, ptab, dtab                      []uint32
}

// fqzArray reads a monotonic table that is stored as run lengths of run
// lengths.
func fqzArray(r *crBuf, n int) []uint32 {
	var runs []int
	last := -1
	for z := 0; z < n && !r.bad; {
		run := int(r.u8())
		runs = append(runs, run)
		z += run
		if run == last {
			c := int(r.u8())
			for i := 0; i < c; i++ {
				runs = append(runs, run)
			}
			z += run * c
		}
		last = run
	}
	out := make([]uint32, 0, n)
	v := uint32(0)
	for j := 0; len(out) < n && j < len(runs); v++ {
		k := 0
		for j < len(runs) {
			p := runs[j]
			j++
			k += p
			if p != 255 {
				break
			}
		}
		for ; k > 0 && len(out) < n; k-- {
			out = append(out, v)
		}
	}
	if len(out) < n {
		r.bad = true
		out = append(out, make([]uint32, n-len(out))...)
	}
	return out
}

// fqzcomp follows the reference implementation (htscodecs), which all files
// so far were written with, where the text of the specification differs: the
// starting context applies to the first quality of a record only, and with
// several parameter blocks the block of a record decides about its length,
// its start and duplicates, while the tables are always those of the first.
func (m *codecMem) fqzcomp(in []byte, size int) ([]byte, error) {
	r := &crBuf{b: in}
	n := r.uint7()
	if r.bad || n != size || r.u8() != 5 {
		return nil, errCramData
	}
	gflags := r.u8()
	nparam, maxSel := 1, 0
	if gflags&1 != 0 {
		nparam = int(r.u8())
		maxSel = nparam
	}
	var stab []uint32
	if gflags&2 != 0 {
		maxSel = int(r.u8())
		stab = fqzArray(r, 256)
	}
	if nparam == 0 {
		return nil, errCramData
	}
	params := make([]fqzParam, nparam)
	maxSym := 0
	for i := range params {
		p := &params[i]
		p.context = uint32(r.u8())
		p.context |= uint32(r.u8()) << 8
		p.flags = r.u8()
		p.maxSym = int(r.u8())
		a, b, c := uint(r.u8()), uint(r.u8()), uint(r.u8())
		p.qbits, p.qshift, p.qloc, p.sloc, p.ploc, p.dloc = a>>4, a&15, b>>4, b&15, c>>4, c&15
		if p.flags&16 != 0 {
			p.qmap = append(append([]byte(nil), r.take(p.maxSym)...), make([]byte, 256)...)
		}
		if p.flags&128 != 0 {
			p.qtab = fqzArray(r, 256)
		} else {
			p.qtab = make([]uint32, 256)
			for j := range p.qtab {
				p.qtab[j] = uint32(j)
			}
		}
		p.ptab, p.dtab = make([]uint32, 1024), make([]uint32, 256)
		if p.flags&32 != 0 {
			p.ptab = fqzArray(r, 1024)
		}
		if p.flags&64 != 0 {
			p.dtab = fqzArray(r, 256)
		}
		for j := range p.ptab {
			p.ptab[j] <<= p.ploc
		}
		for j := range p.dtab {
			p.dtab[j] <<= p.dloc
		}
		maxSym = max(maxSym, p.maxSym)
	}
	p0 := &params[0]
	if r.bad || p0.flags&8 != 0 && maxSel == 0 {
		return nil, errCramData
	}
	k := min(maxSym+1, 256)
	qual, w := m.rows(1<<16, k), uint32(k+1)
	var lens [4][]uint32
	for i := range lens {
		lens[i] = newRow(256)
	}
	dup, rev := newRow(2), newRow(2)
	selm := newRow(min(maxSel+1, 256))
	d := newRangeDec(r)
	out := m.bytes(n)
	type span struct{ at, n int }
	var back []span // qualities stored reversed
	L, first := 0, true
	qmask := uint32(1)<<p0.qbits - 1
	qtab, ptab, dtab := (*[256]uint32)(p0.qtab), (*[1024]uint32)(p0.ptab), (*[256]uint32)(p0.dtab)
	for i := 0; i < n; {
		sel := uint32(0)
		if p0.flags&8 != 0 {
			sel = d.sym(selm)
		}
		x := int(sel)
		if stab != nil {
			x = int(stab[sel])
		}
		if x >= nparam {
			return nil, errCramData
		}
		p := &params[x]
		if p.flags&4 == 0 || first { // 4: all records have the same length
			l := d.sym(lens[0])
			l |= d.sym(lens[1]) << 8
			l |= d.sym(lens[2]) << 16
			l |= d.sym(lens[3]) << 24
			L, first = int(l), false
		}
		if L <= 0 || L > n-i || d.p > len(d.b)+16 {
			return nil, errCramData
		}
		if gflags&4 != 0 && d.sym(rev) != 0 {
			back = append(back, span{i, L})
		}
		if p.flags&2 != 0 && d.sym(dup) != 0 {
			if L > i {
				return nil, errCramData
			}
			copy(out[i:i+L], out[i-L:i])
			i += L
			continue
		}
		ctx := p.context
		var qctx, delta, prev uint32
		sctx := sel << p0.sloc
		rec := out[i : i+L]
		for j := range rec {
			c := (ctx & 0xffff) * w
			q := d.sym(qual[c : c+w : c+w])
			rec[j] = byte(q)
			qctx = qctx<<(p0.qshift&31) + qtab[q&0xff]
			ctx = (qctx&qmask)<<(p0.qloc&31) + ptab[min(L-j, 1023)] + dtab[min(delta, 255)] + sctx
			if prev != q {
				delta++
				prev = q
			}
		}
		i += L
	}
	if p0.qmap != nil {
		for i, q := range out {
			out[i] = p0.qmap[q]
		}
	}
	for _, s := range back {
		q := out[s.at : s.at+s.n]
		for a, b := 0, len(q)-1; a < b; a, b = a+1, b-1 {
			q[a], q[b] = q[b], q[a]
		}
	}
	return out, nil
}
