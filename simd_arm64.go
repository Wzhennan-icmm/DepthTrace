package main

//go:generate sh -c "python3 tools/gen_simd_arm64.py simd > simd_arm64.s"

// useSimd selects the vector loops of simd.go and posbits.go.
var useSimd = useAsm

// The kernels take multiples of 8 (n is rounded down).

//go:noescape
func cumsum8(dst, src *int32, n int, run int32) int32

//go:noescape
func diffstat8(src *int32, n int, run int32, st *depthStat) int32

//go:noescape
func depstat8(d *int32, n int, st *depthStat)

//go:noescape
func add8(dst, a *int32, n int)

//go:noescape
func sub8(dst, a, b *int32, n int)

//go:noescape
func cross8(a, b *int32, n int, t int32) (lost, gained uint32)

// change64 needs p[-1] to p[63].
//
//go:noescape
func change64(p *int32) uint64

// qualbits32 sets bit i of w for lo <= q[i] <= lo+d, for 32 k bases.
//
//go:noescape
func qualbits32(w *uint64, q *byte, k int, lo, d uint32)

// bitadd32 adds bit i of w to cnt[i], for 32 k positions.
//
//go:noescape
func bitadd32(cnt *int32, w *uint64, k int)

// change8 adds sign * (c[i] - c[i-1]) to d[i].
//
//go:noescape
func change8(d, c *int32, n int, sign int32)

// reach64 sets bit i of w for d[i] >= t, for 64 k positions.
//
//go:noescape
func reach64(w *uint64, d *int32, k int, t int32)
