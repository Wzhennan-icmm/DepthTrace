package main

import (
	"context"
	"math/rand"
	"testing"
)

// TestExceed: the sensitivity check counts the positions where B is deeper
// than A and reports the first of them with its depths. With the rules
// swapped there are such positions; the right way round there is none.
func TestExceed(t *testing.T) {
	r := rand.New(rand.NewSource(5))
	bf := randomBAM(t, r, []int64{30000, 9000}, 3000, false)
	defer bf.Close()
	for _, spec := range []string{"u", "q=20", "minid=0.9", "bq=20", "u,q=5,minid=0.8,bq=10,s"} {
		pa, err := ParsePolicy(spec, "A")
		if err != nil {
			t.Fatal(err)
		}
		pb, _, err := sensitivityPolicy(pa)
		if err != nil {
			t.Fatal(err)
		}
		fa, _ := pa.Filter()
		fb, _ := pb.Filter()
		regs := []Region{{Tid: 1, Start: 0, End: 9000}, {Tid: 0, Start: 100, End: 30000}}
		var pos []exceedAt // by comparing two depth runs
		var n int64
		for _, g := range regs {
			var d [2][]int32
			for i, f := range []Filter{fa, fb} {
				d[i] = depthOf(t, bf, g, f)
			}
			for x := range d[0] {
				if d[0][x] > d[1][x] {
					n++
					pos = append(pos, exceedAt{g.Tid, g.Start + int64(x), d[1][x], d[0][x]})
				}
			}
		}
		for _, threads := range []int{1, 3} {
			run := func(a, b Filter) *CompareOpts {
				o := &CompareOpts{File: bf, A: a, B: b, Regions: regs, Thresholds: []int{1}, Threads: threads, Tracks: "none", CheckLE: true}
				if err := Compare(context.Background(), o); err != nil {
					t.Fatal(err)
				}
				return o
			}
			if o := run(fa, fb); o.ExceedN != 0 || o.Exceed != nil {
				t.Errorf("%s, %d threads: B > A at %d positions", spec, threads, o.ExceedN)
			}
			o := run(fb, fa)
			if n == 0 {
				t.Fatalf("%s: nothing to find", spec)
			}
			first := pos[0]
			for _, p := range pos {
				if p.Tid < first.Tid || p.Tid == first.Tid && p.Pos < first.Pos {
					first = p
				}
			}
			if o.ExceedN != n || o.Exceed == nil || *o.Exceed != first {
				t.Errorf("%s swapped, %d threads: %d positions, first %+v; expected %d, %+v", spec, threads, o.ExceedN, o.Exceed, n, first)
			}
		}
	}
}

// depthOf is the depth of every base of a region, from the depth engine.
func depthOf(t *testing.T, bf *BamFile, g Region, f Filter) []int32 {
	s := NewSegment(g.Tid, g.Start, g.End, 1, 0, false)
	if errs, err := ComputeMulti(context.Background(), []FileSegs{{bf, []*Segment{s}}}, f, 2, nil); err != nil || errs[bf] != nil {
		t.Fatal(err, errs[bf])
	}
	d := make([]int32, len(s.Units))
	for i := range d {
		d[i] = int32(s.Units[i].sum)
	}
	return d
}
