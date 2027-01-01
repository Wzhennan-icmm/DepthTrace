package main

// The loops of the rANS decoders for CRAM (cram_codecs.go). They run over the
// part of a block for which the input is known to suffice, without checks;
// what is left at the end is decoded with checks by the callers.
//
// Two families: 4x8 (CRAM 3.0, four states, renewed by bytes) and Nx16 (CRAM
// 3.1, 4 or 32 states, renewed by 16-bit words). Most of the data of a CRAM
// file are quality scores in blocks of about a megabyte with 32 states, for
// which there are vector versions. Whether a state has to be renewed cannot
// be predicted, so none of the loops branches on it.
//
// An entry of a decoding table tells for the low bits of a state the symbol
// (bits 0-7), the position within its range (8-19) and its frequency - 1
// (20-31). With order 1 the table for the symbols that follow symbol s begins
// at s << 12.

import (
	"encoding/binary"
	"sync"
	"time"
	"unsafe"
)

// ransWork is what the loops work on. The assembly knows its layout.
//
// in and out are addresses and not pointers, because they end up behind the
// data they belong to, where a pointer must never point; base keeps the
// memory alive (and off the stack, which can move).
type ransWork struct {
	in   uintptr    // the next input
	out  uintptr    // the next output
	tab  uintptr    // *[...]uint32
	n    int        // steps to do; a step takes a symbol from every state
	part int        // order 1: every state writes its own part of the output, that long
	bits uint       // of a state that choose the table entry
	x    [32]uint32 // the states
	c    [32]uint32 // order 1: symbol before, << 12 (4x8: << 13)

	base ransBase
	end  [4096]byte // the last input, see run; zero after the first 80
}

// ransBase is where the memory of a ransWork begins. The portable loops count
// from there.
type ransBase struct{ in, out, tab unsafe.Pointer }

const (
	ransMask = 1<<12 - 1
	ransLow8 = 1 << 23 // smallest state of 4x8
	ransLow  = 1 << 15 // ... of Nx16
)

func ldw(p unsafe.Pointer) uint32 { return uint32(binary.LittleEndian.Uint16((*[2]byte)(p)[:])) }

// o0 is order 0, Nx16 with states states.
func (w *ransWork) o0(states int) {
	switch {
	case !useRans || states != 4 && states != 32:
		w.o0Go(states)
	case states == 4:
		rans4o0(w)
	default:
		rans32o0(w)
	}
}

// o1 is order 1, Nx16.
func (w *ransWork) o1(states int) {
	switch {
	case !useRans || states != 4 && states != 32:
		w.o1Go(states)
	case states == 4:
		rans4o1(w)
	default:
		rans32o1(w)
	}
}

// b0 and b1 are the orders of 4x8.
func (w *ransWork) b0() {
	if useRans {
		rans8o0(w)
	} else {
		w.b0Go()
	}
}

func (w *ransWork) b1() {
	if useRans {
		rans8o1(w)
	} else {
		w.b1Go()
	}
}

// The states are kept in memory, so that the compiler can use conditional
// moves for them.

func (w *ransWork) o0Go(states int) {
	in, out, tab, x := w.base.in, w.base.out, (*[4096]uint32)(w.base.tab), w.x[:states]
	p, o := w.in-uintptr(in), w.out-uintptr(out)
	for n := w.n; n > 0; n-- {
		for j, s := range x {
			e := tab[s&ransMask]
			*(*byte)(unsafe.Add(out, o+uintptr(j))) = byte(e)
			s = (e>>20+1)*(s>>12) + e>>8&ransMask
			t := s<<16 | ldw(unsafe.Add(in, p))
			p += uintptr((s - ransLow) >> 31 << 1)
			if s < ransLow {
				s = t
			}
			x[j] = s
		}
		o += uintptr(states)
	}
	w.in, w.out = uintptr(in)+p, uintptr(out)+o
}

func (w *ransWork) o1Go(states int) {
	in, out, tab, x := w.base.in, w.base.out, w.base.tab, w.x[:states]
	p, o := w.in-uintptr(in), w.out-uintptr(out)
	mask := uint32(1)<<(w.bits&31) - 1
	for n := w.n; n > 0; n-- {
		q := o
		for j, s := range x {
			e := *(*uint32)(unsafe.Add(tab, uintptr(w.c[j&31]&0xff000|s&mask)<<2))
			*(*byte)(unsafe.Add(out, q)) = byte(e)
			q += uintptr(w.part)
			w.c[j&31] = e & 0xff << 12
			s = (e>>20+1)*(s>>(w.bits&31)) + e>>8&ransMask
			t := s<<16 | ldw(unsafe.Add(in, p))
			p += uintptr((s - ransLow) >> 31 << 1)
			if s < ransLow {
				s = t
			}
			x[j] = s
		}
		o++
	}
	w.in, w.out = uintptr(in)+p, uintptr(out)+o
}

// table8 is the decoding table of one context of order 1 with 4x8. All of
// them have to stay in the second-level cache, which they would not if they
// were made like the others: with 40 quality scores that would be 640 KiB,
// and twice as much for two streams at a time.
type table8 struct {
	sym [4096]uint8 // for the low bits of a state
	fc  [256]uint32 // for a symbol: where its range begins (bits 0-15), its frequency
	_   [3072]uint8 // to the next one: 8 KiB
}

// next is the next state after symbol sym, not renewed yet.
func (t *table8) next(sym uint8, s uint32) uint32 {
	e := t.fc[sym]
	return e>>16*(s>>12) + s&ransMask - e&0xffff
}

// The loops for two streams at a time are quicker where the processor can do
// much at once and has large caches. The programs that run them find out.

// quicker tells whether a takes less time than b.
func quicker(a, b func()) bool {
	best := [2]time.Duration{time.Hour, time.Hour}
	for i := 0; i < 12; i++ {
		t := time.Now()
		if i&1 == 0 {
			a()
		} else {
			b()
		}
		best[i&1] = min(best[i&1], time.Since(t))
	}
	return best[0] < best[1]
}

// madeUpRans fills in with random bytes and tab with 64 symbols that have
// the same frequency.
func madeUpRans(in []byte, tab *[4096]uint32) {
	x := uint32(1)
	for i := range in {
		x = x*1664525 + 1013904223
		in[i] = byte(x >> 24)
	}
	for i := range tab {
		tab[i] = 63<<20 | uint32(i&63)<<8 | uint32(i>>6)
	}
}

// setUp points w at a made-up stream.
func (w *ransWork) setUp(in, out []byte, tab unsafe.Pointer, steps, states int, low uint32) {
	w.base = ransBase{unsafe.Pointer(&in[0]), unsafe.Pointer(&out[0]), tab}
	w.in, w.out, w.tab = uintptr(w.base.in), uintptr(w.base.out), uintptr(tab)
	w.n, w.part, w.bits, w.c = steps, len(out)/states, 12, [32]uint32{}
	for j := range w.x[:states] {
		w.x[j] = low + uint32(in[j])<<8 + uint32(j)
	}
}

// pairs8 tells for order 0 and 1 whether two streams of 4x8 are decoded
// together.
var pairs8 = [2]func() bool{sync.OnceValue(func() bool { return tryPairs8(0) }), sync.OnceValue(func() bool { return tryPairs8(1) })}

func tryPairs8(order int) bool {
	if !useRans {
		return false
	}
	if s := getenv("PAIRS"); s != "" { // for tests
		return s != "0"
	}
	const steps, symbols = 512, 40
	in, out := make([]byte, steps*8+64), make([]byte, steps*4)
	tab := new([4096]uint32)
	madeUpRans(in, tab)
	p := unsafe.Pointer(tab)
	one, two := rans8o0, rans8o0p
	if order == 1 {
		t := make([]table8, symbols)
		for c := range t {
			for i := range t[c].sym {
				t[c].sym[i] = byte(i % 4000 / 100)
			}
			for s := 0; s < symbols; s++ {
				t[c].fc[s] = 100<<16 | uint32(s*100)
			}
		}
		one, two, p = rans8o1, rans8o1p, unsafe.Pointer(&t[0])
	}
	a, b := new(ransWork), new(ransWork)
	set := func() {
		a.setUp(in, out, p, steps, 4, ransLow8)
		b.setUp(in, out, p, steps, 4, ransLow8)
	}
	return quicker(func() { set(); two(a, b) }, func() { set(); one(a); one(b) })
}

// renew8 is the next state of 4x8: a state below 1<<23 takes one byte, one
// below 1<<15 two. The input is at in + p.
func renew8(s uint32, in unsafe.Pointer, p uintptr) (uint32, uintptr) {
	k := uintptr((s-ransLow8)>>31 + (s-ransLow)>>31) // states are below 1<<31
	v := uint64(s)<<32 | uint64(binary.BigEndian.Uint32((*[4]byte)(unsafe.Add(in, p))[:]))
	return uint32(v << (k << 3 & 63) >> 32), p + k
}

func (w *ransWork) b0Go() {
	in, out, tab := w.base.in, w.base.out, (*[4096]uint32)(w.base.tab)
	p, o := w.in-uintptr(in), w.out-uintptr(out)
	x0, x1, x2, x3 := w.x[0], w.x[1], w.x[2], w.x[3]
	for n := w.n; n > 0; n-- {
		e0, e1, e2, e3 := tab[x0&ransMask], tab[x1&ransMask], tab[x2&ransMask], tab[x3&ransMask]
		*(*[4]byte)(unsafe.Add(out, o)) = [4]byte{byte(e0), byte(e1), byte(e2), byte(e3)}
		o += 4
		x0, p = renew8((e0>>20+1)*(x0>>12)+e0>>8&ransMask, in, p)
		x1, p = renew8((e1>>20+1)*(x1>>12)+e1>>8&ransMask, in, p)
		x2, p = renew8((e2>>20+1)*(x2>>12)+e2>>8&ransMask, in, p)
		x3, p = renew8((e3>>20+1)*(x3>>12)+e3>>8&ransMask, in, p)
	}
	w.x[0], w.x[1], w.x[2], w.x[3] = x0, x1, x2, x3
	w.in, w.out = uintptr(in)+p, uintptr(out)+o
}

func (w *ransWork) b1Go() {
	in, out, tab := w.base.in, w.base.out, w.base.tab
	p, o := w.in-uintptr(in), w.out-uintptr(out)
	for n := w.n; n > 0; n-- {
		q := o
		for j := 0; j < 4; j++ {
			s := w.x[j&3]
			t := (*table8)(unsafe.Add(tab, w.c[j&3]&(255<<13)))
			sym := t.sym[s&ransMask]
			*(*byte)(unsafe.Add(out, q)) = sym
			q += uintptr(w.part)
			w.c[j&3] = uint32(sym) << 13
			w.x[j&3], p = renew8(t.next(sym, s), in, p)
		}
		o++
	}
	w.in, w.out = uintptr(in)+p, uintptr(out)+o
}

// start reads the states. They have to be in the range that the encoders
// keep to; everything the loops do relies on it.
func (w *ransWork) start(r *crBuf, states int, low uint32) bool {
	ok := true
	for j := range w.x[:states] {
		w.x[j] = r.u32()
		ok = ok && w.x[j]-low < 1<<31-low
	}
	w.c = [32]uint32{}
	return ok && !r.bad
}

// ransRun is how far a stream is.
type ransRun struct {
	w           *ransWork
	b           []byte
	p           int // where the input continues in b
	base        int // of b in the stream
	steps, done int
	need        int // bytes that a step takes at most
	end         bool
}

// begin prepares steps steps from position p of the input. The loops may look
// at 16 bytes more than a step takes, so the end of the input goes through a
// buffer with zeros behind it. What is left then is little, or the data are
// damaged.
func (w *ransWork) begin(b []byte, p, steps, need int, tab []uint32, out []byte) ransRun {
	w.base = ransBase{unsafe.Pointer(unsafe.SliceData(b)), unsafe.Pointer(unsafe.SliceData(out)), unsafe.Pointer(unsafe.SliceData(tab))}
	w.out, w.tab = uintptr(w.base.out), uintptr(w.base.tab)
	return ransRun{w: w, b: b, p: p, steps: steps, need: need}
}

// ready sets w.n to the number of steps that a loop can do now; it returns
// false at the end.
func (r *ransRun) ready() bool {
	w := r.w
	for r.done < r.steps {
		if w.n = min(r.steps-r.done, (len(r.b)-r.p-16)/r.need); w.n > 0 {
			w.in = uintptr(w.base.in) + uintptr(r.p)
			return true
		}
		if r.end {
			break
		}
		clear(w.end[:r.need+16])
		copy(w.end[:], r.b[r.p:])
		r.base, r.b, r.p, r.end = r.base+r.p, w.end[:], 0, true
		w.base.in = unsafe.Pointer(&w.end)
	}
	return false
}

// did books n steps of a loop.
func (r *ransRun) did(n int) {
	r.p = int(r.w.in - uintptr(r.w.base.in))
	r.done += n
}

// finish does the steps that are left, and tells how many were done in all
// and where the input continues.
func (r *ransRun) finish(loop func()) (done, p int) {
	for r.ready() {
		n := r.w.n
		loop()
		r.did(n)
	}
	r.w.base = ransBase{}
	return r.done, r.base + r.p
}

// run does steps steps.
func (w *ransWork) run(b []byte, p, steps, need int, tab []uint32, out []byte, loop func()) (done, q int) {
	r := w.begin(b, p, steps, need, tab, out)
	return r.finish(loop)
}

// together does steps of two streams at once, as long as both have some.
func (a *ransRun) together(b *ransRun, loop func(a, b *ransWork)) {
	for a.ready() && b.ready() {
		n := min(a.w.n, b.w.n)
		a.w.n, b.w.n = n, n
		loop(a.w, b.w)
		a.did(n)
		b.did(n)
	}
}

// fillSym fills the entries of one symbol, which are as many as its
// frequency.
func fillSym(tab []uint32, sym byte) {
	e := uint32(sym) | uint32(len(tab)-1)<<20
	if useRans && len(tab) >= 16 {
		n := len(tab) &^ 15
		fillsym16(unsafe.SliceData(tab), n, e)
		tab = tab[n:]
		e += uint32(n) << 8
	}
	for i := range tab {
		tab[i] = e
		e += 1 << 8
	}
}
