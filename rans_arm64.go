package main

//go:generate sh -c "python3 tools/gen_simd_arm64.py rans > rans_arm64.s"

// useRans selects the assembly loops of rans_arm64.s.
var useRans = useAsm

//go:noescape
func rans32o0(w *ransWork)

//go:noescape
func rans32o1(w *ransWork)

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

func setRans(on bool) { useRans = on }
