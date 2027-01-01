package main

import (
	"math/rand"
	"reflect"
	"testing"
)

func TestDepthLoops(t *testing.T) {
	eachLoop(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(5))
		for rep := 0; rep < 3000; rep++ {
			n := r.Intn(200)
			if rep%50 == 0 {
				n = 5000 + r.Intn(100000)
			}
			off := r.Intn(9)
			top := []int32{3, 60, 100000, 1 << 29}[r.Intn(4)]
			d := make([]int32, off+n) // depths
			diff := make([]int32, off+n)
			run := r.Int31n(top)
			prev := run
			want := newDepthStat()
			for i := off; i < off+n; i++ {
				if r.Intn(3) == 0 {
					d[i] = r.Int31n(top)
				} else {
					d[i] = prev
				}
				if r.Intn(4) == 0 {
					d[i] = 0
				}
				diff[i] = d[i] - prev
				prev = d[i]
				x := uint32(d[i])
				want.sum += uint64(x)
				if x == 0 {
					want.zeros++
				}
				want.mn, want.mx = min(want.mn, x), max(want.mx, x)
			}
			if got := depStat(d[off:]); got != want {
				t.Fatalf("depStat n=%d: %+v, want %+v", n, got, want)
			}
			if got, last := diffStat(diff[off:], run); got != want || last != prev {
				t.Fatalf("diffStat n=%d: %+v %d, want %+v %d", n, got, last, want, prev)
			}
			out := make([]int32, n)
			if last := cumsum(out, diff[off:], run); last != prev {
				t.Fatalf("cumsum n=%d: %d, want %d", n, last, prev)
			}
			for i, v := range out {
				if v != d[off+i] {
					t.Fatalf("cumsum n=%d: position %d", n, i)
				}
			}
			if last := cumsum(diff[off:], diff[off:], run); last != prev || n > 0 && diff[off+n-1] != prev {
				t.Fatal("cumsum in place")
			}
		}
	})
}

func TestCompareLoops(t *testing.T) {
	eachLoop(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(6))
		for rep := 0; rep < 3000; rep++ {
			n := r.Intn(400)
			off := r.Intn(9)
			top := []int32{2, 40, 1 << 30}[r.Intn(3)]
			a, b := make([]int32, off+n), make([]int32, off+n)
			va, vb := r.Int31n(top), r.Int31n(top)
			stay := 1 + r.Intn(100)
			for i := range a {
				if r.Intn(stay) == 0 {
					va = r.Int31n(top)
				}
				if r.Intn(stay) == 0 {
					vb = r.Int31n(top)
				}
				a[i], b[i] = va, vb
			}
			a, b = a[off:], b[off:]
			dst := make([]int32, n)
			subtract(dst, a, b)
			addTo(dst, b)
			for i := range a {
				if dst[i] != a[i] {
					t.Fatalf("addTo n=%d position %d", n, i)
				}
			}
			subtract(dst, a, b)
			th := r.Int31n(top+2) - 1
			var lost, gained int64
			for i := range a {
				if dst[i] != a[i]-b[i] {
					t.Fatalf("subtract n=%d position %d", n, i)
				}
				if a[i] >= th && b[i] < th {
					lost++
				}
				if b[i] >= th && a[i] < th {
					gained++
				}
			}
			if l, g := crossings(a, b, th); l != lost || g != gained {
				t.Fatalf("crossings n=%d t=%d: %d %d, want %d %d", n, th, l, g, lost, gained)
			}
			w := make([]uint64, (n+63)>>6)
			reachBits(w, a, th)
			for i := range w {
				var x uint64
				for k := i << 6; k < min(i<<6+64, n); k++ {
					if a[k] >= th {
						x |= 1 << (k & 63)
					}
				}
				if w[i] != x {
					t.Fatalf("reachBits n=%d t=%d: word %d is %x, want %x", n, th, i, w[i], x)
				}
			}
			end := 0
			prev := int32(-1)
			runs(a, func(i, j int, v int32) {
				if i != end || j <= i || v == prev && i > 0 {
					t.Fatalf("run %d-%d after %d", i, j, end)
				}
				for k := i; k < j; k++ {
					if a[k] != v {
						t.Fatalf("run %d-%d of %d: position %d is %d", i, j, v, k, a[k])
					}
				}
				end, prev = j, v
			})
			if end != n {
				t.Fatalf("runs end at %d of %d", end, n)
			}
		}
	})
}

func BenchmarkDepthLoops(b *testing.B) {
	r := rand.New(rand.NewSource(5))
	diff := make([]int32, 1<<20)
	out := make([]int32, 1<<20)
	for i := range diff {
		if i%5 == 0 {
			diff[i] = r.Int31n(3)
		} else if i%5 == 2 {
			diff[i] = -diff[i-2]
		}
	}
	b.Run("cumsum", func(b *testing.B) {
		b.SetBytes(1 << 20)
		for i := 0; i < b.N; i++ {
			cumsum(out, diff, 0)
		}
	})
	b.Run("diffStat1000", func(b *testing.B) {
		b.SetBytes(1 << 20)
		for i := 0; i < b.N; i++ {
			run := int32(0)
			for k := 0; k < 1<<20; k += 1000 {
				_, run = diffStat(diff[k:min(k+1000, 1<<20)], run)
			}
		}
	})
	b.Run("depStat100", func(b *testing.B) {
		b.SetBytes(1 << 20)
		for i := 0; i < b.N; i++ {
			for k := 0; k < 1<<20; k += 100 {
				depStat(out[k:min(k+100, 1<<20)])
			}
		}
	})
}

// Windows side by side, computed by both functions for windows.
func TestInARow(t *testing.T) {
	r := rand.New(rand.NewSource(9))
	for i := 0; i < 3000; i++ {
		n := 1 + r.Intn(3000)
		nf := 1 + r.Intn(3)
		W := int64(1 + r.Intn(400))
		x := &xtask{tid: 1, ts: int64(r.Intn(5000)), reg: 2}
		x.te = x.ts + int64(n)
		rg := Region{Start: x.ts - int64(r.Intn(int(x.ts)+1)), End: x.te + int64(r.Intn(300))}
		w := &worker{}
		for k := 0; k < nf; k++ {
			d := make([]int32, n)
			for j := range d {
				d[j] = int32(r.Intn(4))
			}
			w.depths = append(w.depths, d)
		}
		var seq []byte
		if r.Intn(2) == 0 {
			seq = make([]byte, n)
			for j := range seq {
				seq[j] = "ACGTNacgtn"[r.Intn(10)]
			}
		}
		a, b := w.inARow(x, rg, W, seq, nf, false), w.slide(x, rg, W, W, seq, nf, true)
		if !reflect.DeepEqual(a, b) {
			t.Fatalf("windows of %d in %d-%d: %+v\nwant %+v", W, x.ts, x.te, a, b)
		}
		// windows and steps with a common divisor, from cells
		g := int64(1 + r.Intn(60))
		W, S := g*int64(1+r.Intn(12)), g*int64(1+r.Intn(15))
		a, b = w.slideCells(x, rg, W, S, g, seq, nf, false), w.slide(x, rg, W, S, seq, nf, true)
		if !reflect.DeepEqual(a, b) {
			t.Fatalf("windows of %d every %d in %d-%d: %+v\nwant %+v", W, S, x.ts, x.te, a, b)
		}
		// no alignments: the same as from arrays of zeros
		a = w.slideCells(x, rg, W, S, g, seq, nf, true)
		c := w.inARow(x, rg, W, seq, nf, true)
		for k := range w.depths {
			clear(w.depths[k])
		}
		if b = w.slide(x, rg, W, S, seq, nf, true); !reflect.DeepEqual(a, b) {
			t.Fatalf("no reads, windows of %d every %d: %+v\nwant %+v", W, S, a, b)
		}
		if d := w.slide(x, rg, W, W, seq, nf, true); !reflect.DeepEqual(c, d) {
			t.Fatalf("no reads, windows of %d: %+v\nwant %+v", W, c, d)
		}
	}
}
