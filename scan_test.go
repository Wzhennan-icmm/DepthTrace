package main

import (
	"bufio"
	"bytes"
	"context"
	"fmt"
	"math/rand"
	"reflect"
	"slices"
	"strings"
	"testing"
)

// The runs that change nothing are left out, and nothing else.
func TestFlipsLeftOut(t *testing.T) {
	eachLoop(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(8))
		for rep := 0; rep < 400; rep++ {
			n := r.Intn(3000)
			a, b := make([]int32, n), make([]int32, n)
			va, vb := int32(20), int32(20)
			stay := 1 + r.Intn(600)
			for i := range a {
				if r.Intn(stay) == 0 {
					va, vb = r.Int31n(40), r.Int31n(40)
				}
				a[i], b[i] = va, vb
			}
			T := uint32(r.Intn(42))
			var want []flipRun
			for _, x := range appendFlips(nil, a, b, T, 1, 7, true) {
				if x.State == stBelow || x.State == stAbove {
					want = append(want, x)
				}
			}
			if got := appendFlips(nil, a, b, T, 1, 7, false); !reflect.DeepEqual(got, want) {
				t.Fatalf("n=%d T=%d: %d runs, want %d", n, T, len(got), len(want))
			}
		}
	})
}

// scanSlowly does what scanJob.work does, a base at a time, and returns the
// runs of positions.tsv as well.
func scanSlowly(j *scanJob, ivs []*cmpInterval, p *depthPiece) (*scanPart, []scanRun) {
	nr, nt := len(j.rules), len(j.thr)
	out := &scanPart{hist: make([]map[uint64]int64, nt)}
	var runs []scanRun
	reach := func(k, i int) (m uint64) {
		for r, d := range p.D {
			if int64(d[i]) >= int64(j.thr[k]) {
				m |= 1 << r
			}
		}
		return
	}
	for k := range out.hist {
		out.hist[k] = map[uint64]int64{}
		for i := 0; i < p.N; i++ {
			out.hist[k][reach(k, i)]++
		}
	}
	for i := 0; i < p.N; i++ {
		x := scanRun{tid: p.Tid, s: p.Start + int64(i), e: p.Start + int64(i) + 1, mn: p.D[0][i], mx: p.D[0][i]}
		for _, d := range p.D {
			x.mn, x.mx = min(x.mn, d[i]), max(x.mx, d[i])
		}
		depends := false
		for k := range j.thr {
			m := reach(k, i)
			x.mask = append(x.mask, m)
			depends = depends || m != 0 && m != j.full()
		}
		if j.positions == "depends" && !depends {
			continue
		}
		if l := len(runs); l > 0 {
			if o := &runs[l-1]; o.e == x.s && o.mn == x.mn && o.mx == x.mx && reflect.DeepEqual(o.mask, x.mask) {
				o.e = x.e
				continue
			}
		}
		runs = append(runs, x)
	}
	for _, iv := range ivs {
		x := newScanIv(iv, nr, nt)
		some := false
		for i := range p.N {
			if at := p.Start + int64(i); iv.Tid != p.Tid || at < iv.Start || at >= iv.End {
				continue
			}
			some = true
			for r, d := range p.D {
				x.sum[r] += uint64(d[i])
				if d[i] > 0 {
					x.cov[r]++
				}
				x.minD[r], x.maxD[r] = min(x.minD[r], d[i]), max(x.maxD[r], d[i])
			}
			for k := range j.thr {
				m := reach(k, i)
				for r := range p.D {
					x.reach[k][r] += int64(m >> r & 1)
				}
				if m == j.full() {
					x.all[k]++
				}
				if m == 0 {
					x.none[k]++
				}
			}
		}
		if some {
			out.ivs = append(out.ivs, x)
		}
	}
	return out, runs
}

func TestScanWork(t *testing.T) {
	eachLoop(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(9))
		for rep := 0; rep < 300; rep++ {
			nr, nt := 1+r.Intn(6), 1+r.Intn(3)
			if rep%20 == 0 {
				nr = 60 + r.Intn(5)
			}
			j := &scanJob{rules: make([]namedRule, nr), positions: []string{"all", "depends"}[r.Intn(2)], bf: &BamFile{Refs: []Ref{{Name: "a"}, {Name: "chrB"}}}, base: r.Intn(nr)}
			for i := range j.rules {
				j.rules[i].Name = fmt.Sprint("r", i)
			}
			for len(j.thr) < nt {
				j.thr = append(j.thr, 1+r.Intn(30))
			}
			p := &depthPiece{Tid: 1, Start: int64(r.Intn(1000)), N: 1 + r.Intn(1500)}
			if rep%7 == 0 {
				p.N = 64 * (1 + r.Intn(5))
			}
			stay := 1 + r.Intn(200)
			base := int32(r.Intn(30))
			p.D = make([][]int32, nr)
			for i := range p.D {
				p.D[i] = make([]int32, p.N)
			}
			for i := 0; i < p.N; i++ {
				if r.Intn(stay) == 0 {
					base = int32(r.Intn(40))
				}
				for k := range p.D {
					p.D[k][i] = base
					if r.Intn(stay) == 0 {
						p.D[k][i] = int32(r.Intn(int(base) + 1))
					}
				}
			}
			var ivs []*cmpInterval
			at := int64(0)
			for id := 1; at < 3000; id++ {
				at += int64(r.Intn(300))
				e := at + 1 + int64(r.Intn(900))
				ivs = append(ivs, &cmpInterval{ID: id, Tid: 1, Start: at, End: e})
				at = e
			}
			got := j.work(newIntervalIndex(ivs), true)(p).(*scanPart)
			want, runs := scanSlowly(j, ivs, p)
			if !reflect.DeepEqual(got.hist, want.hist) {
				t.Fatalf("%d rules, %d thresholds, %d bases: sets %v, want %v", nr, nt, p.N, got.hist, want.hist)
			}
			slices.SortFunc(got.ivs, func(a, b *scanIv) int { return a.iv.ID - b.iv.ID })
			if !reflect.DeepEqual(got.ivs, want.ivs) {
				for i := range got.ivs {
					if i < len(want.ivs) && !reflect.DeepEqual(got.ivs[i], want.ivs[i]) {
						t.Logf("%+v %+v, want %+v", *got.ivs[i].iv, got.ivs[i], want.ivs[i])
						break
					}
				}
				t.Fatalf("%d rules, %d thresholds, %d bases: intervals differ: %d, want %d", nr, nt, p.N, len(got.ivs), len(want.ivs))
			}
			// the lines, from one piece and from several
			var lines []string
			for i := range runs {
				lines = append(lines, string(j.posLine(nil, &runs[i])))
			}
			text := [][]string{lines}
			for k := range j.thr {
				lines = nil
				var open scanRun
				for _, x := range append(runs, scanRun{mask: make([]uint64, nt)}) {
					if m := x.mask[k : k+1]; open.e == x.s && open.mask != nil && open.mask[0] == m[0] && m[0] != 0 && m[0] != j.full() {
						open.e = x.e
						continue
					}
					if open.mask != nil {
						lines = append(lines, string(j.depLine(nil, &open)))
					}
					open = scanRun{}
					if m := x.mask[k]; m != 0 && m != j.full() {
						open = scanRun{tid: x.tid, s: x.s, e: x.e, mask: []uint64{m}}
					}
				}
				text = append(text, lines)
			}
			for cuts := 0; cuts < 4; cuts++ {
				at := []int{0, p.N}
				for i := 0; i < cuts; i++ {
					at = append(at, r.Intn(p.N+1))
				}
				slices.Sort(at)
				bufs := make([]bytes.Buffer, 1+nt)
				writers := []*scanWriter{{w: bufio.NewWriter(&bufs[0]), line: j.posLine, same: sameRun}}
				for k := range j.thr {
					writers = append(writers, &scanWriter{w: bufio.NewWriter(&bufs[1+k]), line: j.depLine, same: sameDeps})
				}
				for i := 1; i < len(at); i++ {
					s, e := at[i-1], at[i]
					if s == e {
						continue
					}
					q := &depthPiece{Tid: p.Tid, Start: p.Start + int64(s), N: e - s}
					for _, d := range p.D {
						q.D = append(q.D, d[s:e])
					}
					part := j.work(newIntervalIndex(nil), true)(q).(*scanPart)
					for k, x := range writers {
						l := &part.pos
						if k > 0 {
							l = &part.deps[k-1]
						}
						if err := x.add(l); err != nil {
							t.Fatal(err)
						}
					}
				}
				for k, x := range writers {
					x.flush()
					x.w.Flush()
					if w := strings.Join(text[k], ""); bufs[k].String() != w {
						t.Fatalf("%d rules, %d thresholds, %d bases in %d pieces, %s: file %d differs: %d bytes, want %d", nr, nt, p.N, cuts+1, j.positions, k, bufs[k].Len(), len(w))
					}
				}
			}
		}
	})
}

// The depth under a rule does not depend on the other rules of the pass.
func TestMultiDepth(t *testing.T) {
	r := rand.New(rand.NewSource(10))
	for round := 0; round < 4; round++ {
		bf := randomBAM(t, r, []int64{200_000, 50_000}, []int{5000, 500}[round%2], round%2 == 1)
		regs := []Region{{Tid: 0, Start: 0, End: 200_000}, {Tid: 1, Start: 1000, End: 20_000}, {Tid: 1, Start: 20_100, End: 41_000}}
		count := func(fs []Filter) (d [][]int32, c []ruleCounts) {
			d = make([][]int32, len(fs))
			c, err := multiDepth(context.Background(), []depthSource{{bf: bf, fs: fs}}, regs, 3, nil, func(p *depthPiece) any {
				o := make([][]int32, len(fs))
				for i := range o {
					o[i] = append(o[i], p.D[i]...)
				}
				return o
			}, func(v any) error {
				for i, x := range v.([][]int32) {
					d[i] = append(d[i], x...)
				}
				return nil
			})
			if err != nil {
				t.Fatal(err)
			}
			return d, c
		}
		for i := 0; i < 12; i++ {
			fs := []Filter{DefaultFilter()}
			for len(fs) < 2+r.Intn(6) {
				f := randomFilter(r)
				if r.Intn(2) == 0 { // one that goes the quick way
					f = Filter{Excl: []uint16{1796, 0, 3844}[r.Intn(3)], MinMapQ: r.Intn(40), NoOverlap: r.Intn(3) == 0, OverlapFirst: r.Intn(2) == 0, MapQ255Drop: r.Intn(3) == 0}
					f.OverlapFirst = f.OverlapFirst && f.NoOverlap
				}
				fs = append(fs, f)
			}
			d, c := count(fs)
			for k, f := range fs {
				one, n := count([]Filter{f})
				if !reflect.DeepEqual(d[k], one[0]) || c[k] != n[0] {
					t.Fatalf("round %d: rule %+v counts otherwise with %d others: %+v, alone %+v", round, f, len(fs)-1, c[k], n[0])
				}
			}
		}
	}
}
