package main

// Per-base loops over depth, with AVX2 and NEON versions of the inner part
// (simd_amd64.s, simd_arm64.s). A difference array holds, for every position,
// the change of depth from the position before; its running sum is the depth.

import (
	"math"
	"math/bits"
)

// depthStat summarizes the depth of a run of positions.
type depthStat struct {
	sum    uint64
	zeros  uint32 // positions with depth 0
	mn, mx uint32
}

func newDepthStat() depthStat { return depthStat{mn: math.MaxUint32} }

func (s *depthStat) add(o *depthStat) {
	s.sum += o.sum
	s.zeros += o.zeros
	s.mn = min(s.mn, o.mn)
	s.mx = max(s.mx, o.mx)
}

// one adds a single position.
func (s *depthStat) one(d uint32) {
	s.sum += uint64(d)
	s.zeros += 1 - (d|-d)>>31
	s.mn = min(s.mn, d)
	s.mx = max(s.mx, d)
}

const simdMin = 16 // shorter runs are not worth a call

// cumsum writes the running sum of src, starting from run, to dst and
// returns its last value. dst and src may be the same slice.
func cumsum(dst, src []int32, run int32) int32 {
	i := 0
	dst = dst[:len(src)]
	if useSimd && len(src) >= simdMin {
		run = cumsum8(&dst[0], &src[0], len(src), run)
		i = len(src) &^ 7
	}
	for ; i < len(src); i++ {
		run += src[i]
		dst[i] = run
	}
	return run
}

// diffStat returns the statistics of the running sum of diff, starting from
// run, and its last value.
func diffStat(diff []int32, run int32) (depthStat, int32) {
	st := newDepthStat()
	i := 0
	if useSimd && len(diff) >= simdMin {
		run = diffstat8(&diff[0], len(diff), run, &st)
		i = len(diff) &^ 7
	}
	for _, v := range diff[i:] {
		run += v
		st.one(uint32(run))
	}
	return st, run
}

// depStat returns the statistics of a run of depths.
func depStat(d []int32) depthStat {
	st := newDepthStat()
	i := 0
	if useSimd && len(d) >= simdMin {
		depstat8(&d[0], len(d), &st)
		i = len(d) &^ 7
	}
	for _, v := range d[i:] {
		st.one(uint32(v))
	}
	return st
}

// grow returns a slice of at least n elements, b if it is large enough.
func grow(b []int32, n int) []int32 {
	if cap(b) < n {
		return make([]int32, n)
	}
	return b[:cap(b)]
}

// addTo adds a to dst.
func addTo(dst, a []int32) {
	n := len(dst)
	a = a[:n]
	i := 0
	if useSimd && n >= simdMin {
		add8(&dst[0], &a[0], n)
		i = n &^ 7
	}
	for ; i < n; i++ {
		dst[i] += a[i]
	}
}

// subtract writes a - b to dst.
func subtract(dst, a, b []int32) {
	n := len(dst)
	a, b = a[:n], b[:n]
	i := 0
	if useSimd && n >= simdMin {
		sub8(&dst[0], &a[0], &b[0], n)
		i = n &^ 7
	}
	for ; i < n; i++ {
		dst[i] = a[i] - b[i]
	}
}

// crossings counts the positions where a reaches t and b does not, and the
// other way round.
func crossings(a, b []int32, t int32) (lost, gained int64) {
	n := len(a)
	b = b[:n]
	i := 0
	if useSimd && n >= simdMin && t > math.MinInt32 {
		l, g := cross8(&a[0], &b[0], n, t)
		lost, gained = int64(l), int64(g)
		i = n &^ 7
	}
	for ; i < n; i++ {
		if a[i] >= t && b[i] < t {
			lost++
		} else if b[i] >= t && a[i] < t {
			gained++
		}
	}
	return
}

// reachBits makes w the set of the positions with depth t or more.
func reachBits(w []uint64, d []int32, t int32) {
	i := 0
	if useSimd && len(d) >= 64 && t > math.MinInt32 {
		reach64(&w[0], &d[0], len(d)>>6, t)
		i = len(d) &^ 63
	}
	for ; i < len(d); i += 64 {
		var x uint64
		for k, v := range d[i:min(i+64, len(d))] {
			if v >= t {
				x |= 1 << k
			}
		}
		w[i>>6] = x
	}
}

// runs calls fn for every maximal run [i, j) of equal values in d.
func runs(d []int32, fn func(i, j int, v int32)) {
	if len(d) == 0 {
		return
	}
	start, i := 0, 1
	if useSimd {
		for ; i+64 <= len(d); i += 64 {
			for m := change64(&d[i]); m != 0; m &= m - 1 {
				k := i + bits.TrailingZeros64(m)
				fn(start, k, d[start])
				start = k
			}
		}
	}
	for ; i < len(d); i++ {
		if d[i] != d[start] {
			fn(start, i, d[start])
			start = i
		}
	}
	fn(start, len(d), d[start])
}
