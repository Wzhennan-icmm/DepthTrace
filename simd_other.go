//go:build !amd64 && !arm64

package main

var useSimd = false

func cumsum8(dst, src *int32, n int, run int32) int32             { panic("no simd") }
func diffstat8(src *int32, n int, run int32, st *depthStat) int32 { panic("no simd") }
func depstat8(d *int32, n int, st *depthStat)                     { panic("no simd") }
func sub8(dst, a, b *int32, n int)                                { panic("no simd") }
func cross8(a, b *int32, n int, t int32) (lost, gained uint32)    { panic("no simd") }
func change64(p *int32) uint64                                    { panic("no simd") }
func add8(dst, a *int32, n int)                                   { panic("no simd") }
func qualbits32(w *uint64, q *byte, k int, lo, d uint32)          { panic("no simd") }
func bitadd32(cnt *int32, w *uint64, k int)                       { panic("no simd") }
func change8(d, c *int32, n int, sign int32)                      { panic("no simd") }
func reach64(w *uint64, d *int32, k int, t int32)                 { panic("no simd") }
