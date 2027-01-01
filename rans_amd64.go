package main

import (
	"sync"
	"unsafe"
)

// useRans selects the assembly loops of rans_amd64.s, which need LZCNT in
// addition to what the others need.
var useRans = useAsm && func() bool {
	if max, _, _, _ := cpuid(0x80000000, 0); max < 0x80000001 {
		return false
	}
	_, _, c, _ := cpuid(0x80000001, 0)
	return c>>5&1 != 0
}()

//go:noescape
func rans32o0x(w *ransWork, perm *[256][8]uint8)

//go:noescape
func rans32o1x(w *ransWork, perm *[256][8]uint8, rows *byte)

// rans32o0s and rans32o1s do the same without gather instructions.
//
//go:noescape
func rans32o0s(w *ransWork, perm *[256][8]uint8)

//go:noescape
func rans32o1s(w *ransWork, perm *[256][8]uint8, rows *byte)

//go:noescape
func columns16(dst uintptr, part int, rows *byte)

//go:noescape
func rans4o0(w *ransWork)

//go:noescape
func rans4o1(w *ransWork)

//go:noescape
func rans8o0(w *ransWork)

//go:noescape
func rans8o1(w *ransWork)

// rans8o0p and rans8o1p do a.n steps with both.
//
//go:noescape
func rans8o0p(a, b *ransWork)

//go:noescape
func rans8o1p(a, b *ransWork)

//go:noescape
func fillsym16(tab *uint32, n int, e uint32)

// ransPerm tells for a set of lanes which of the next words each one takes.
var ransPerm = func() (t [256][8]uint8) {
	for m := range t {
		k := uint8(0)
		for i := range t[m] {
			if m>>i&1 != 0 {
				t[m][i] = k
				k++
			}
		}
	}
	return
}()

// useGather tells whether this processor is quicker with gather instructions.
// That differs a lot between processors that all have AVX2, and with their
// microcode.
var useGather = sync.OnceValue(func() bool {
	if s := getenv("GATHER"); s != "" { // for tests
		return s != "0"
	}
	const steps = 96
	w, in, out := new(ransWork), make([]byte, steps*64+64), make([]byte, steps*32)
	tab := new([4096]uint32)
	madeUpRans(in, tab)
	run := func(loop func(*ransWork, *[256][8]uint8)) func() {
		return func() {
			w.setUp(in, out, unsafe.Pointer(tab), steps, 32, ransLow)
			loop(w, &ransPerm)
		}
	}
	return quicker(run(rans32o0x), run(rans32o0s))
})

func rans32o0(w *ransWork) {
	if useGather() {
		rans32o0x(w, &ransPerm)
	} else {
		rans32o0s(w, &ransPerm)
	}
}

// rans32o1 decodes rows of 32 symbols and turns 16 of them into columns.
func rans32o1(w *ransWork) {
	var rows [64 * 32]byte
	for n := w.n; n > 0; {
		k := min(n, 64) &^ 15
		if k == 0 {
			w.n = n
			w.o1Go(32)
			return
		}
		w.n = k
		if useGather() {
			rans32o1x(w, &ransPerm, &rows[0])
		} else {
			rans32o1s(w, &ransPerm, &rows[0])
		}
		for i := 0; i < k; i += 16 {
			columns16(w.out, w.part, &rows[i*32])
			w.out += 16
		}
		n -= k
	}
}

func setRans(on bool) { useRans = on }
