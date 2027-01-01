package main

import (
	"bytes"
	"context"
	"fmt"
	"io"
	"math/rand"
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"
)

// The quick way of compare gives the same as the general one, which it takes
// when evidence is asked for; and depth is that of the export.
func TestCompareSets(t *testing.T) {
	eachLoop(t, testCompareSets)
}

func testCompareSets(t *testing.T) {
	oldTiles := tiles
	defer func() { tiles = oldTiles }()
	r := rand.New(rand.NewSource(11))
	refs := []int64{300_000, 90_000}
	differ := 0
	for round := 0; round < 4; round++ {
		long := round%2 == 1
		bf := randomBAM(t, r, refs, []int{6000, 600}[round%2], long)
		var starts [2][]int64 // of alignments
		newRecordReader(bf.f, bf.Size).scan(bf.FirstVoff, ^uint64(0), func(rec []byte, _ uint64) bool {
			if tid := int32(le32(rec)); tid >= 0 && tid < 2 {
				starts[tid] = append(starts[tid], int64(int32(le32(rec[4:]))))
			}
			return true
		})
		for i := 0; i < 14; i++ {
			filter := func() Filter {
				f := randomFilter(r)
				if r.Intn(2) == 0 {
					f.MinBaseQ = r.Intn(45)
					f.NoQualDrop = r.Intn(3) == 0
					f.NoSeqDrop = r.Intn(3) == 0
				}
				return f
			}
			a, b := filter(), filter()
			if r.Intn(2) == 0 { // differ in little
				b = a
				switch r.Intn(4) {
				case 0:
					b.MinBaseQ = r.Intn(45)
				case 1:
					b.CountDel = !a.CountDel
				case 2:
					b.CountDel, b.MinBaseQ = !a.CountDel, 20
				default:
					b.MinMapQ = 30
				}
			}
			var regs []Region
			for k := r.Intn(4); k >= 0; k-- {
				tid := r.Intn(2)
				s := r.Int63n(refs[tid])
				e := min(s+1+r.Int63n(150_000), refs[tid])
				if x := starts[tid][r.Intn(len(starts[tid]))]; r.Intn(2) == 0 && x > s { // an alignment starts at the end
					e = x
				}
				regs = append(regs, Region{Tid: tid, Start: s, End: e})
			}
			win := []int64{0, 7, 500, 1000, 70_000}[r.Intn(5)]
			if long && win == 7 { // the lists take too long
				win = 200
			}
			o := CompareOpts{File: bf, Regions: regs, Window: win, A: a, B: b,
				Thresholds: []int{1, 5, 20}, Threads: 1 + r.Intn(3), Tracks: "all", Gzip: "no"}
			run := func(evidence bool) (*CompareOpts, map[string]string) {
				x := o
				x.OutDir = filepath.Join(t.TempDir(), "out")
				if evidence {
					x.EvidOut = io.Discard
				}
				if err := Compare(context.Background(), &x); err != nil {
					t.Fatal(err)
				}
				tracks := map[string]string{}
				for _, p := range x.Outputs {
					text, err := os.ReadFile(p)
					if err != nil {
						t.Fatal(err)
					}
					tracks[filepath.Base(p)] = string(text)
				}
				return &x, tracks
			}
			quick, tq := run(false)
			lists, tl := run(true)
			if !reflect.DeepEqual(tq, tl) {
				t.Fatalf("tracks differ: %+v against %+v in %v", a, b, regs)
			}
			if quick.Reads != lists.Reads || quick.Undet != lists.Undet {
				t.Fatalf("reads %v %v, want %v %v: %+v against %+v", quick.Reads, quick.Undet, lists.Reads, lists.Undet, a, b)
			}
			if !reflect.DeepEqual(quick.RegionReasons, lists.RegionReasons) {
				t.Fatalf("reasons of regions differ: %+v against %+v", a, b)
			}
			for k, x := range quick.Intervals {
				if y := lists.Intervals[k]; !reflect.DeepEqual(x, y) {
					t.Fatalf("interval %d differs: %+v\nwant %+v\n%+v against %+v", k, x, y, a, b)
				} else if len(x.reasons) > 0 {
					differ++
				}
			}
			// from summary tiles, as in the viewer
			if a.MinBaseQ <= 0 && b.MinBaseQ <= 0 {
				tiles = newTileStore(64 << 20)
				summary, ts := run(false)
				if n, _, _, _ := tiles.stats(); n == 0 {
					t.Fatal("the tiles are not used")
				}
				tiles = nil
				if !reflect.DeepEqual(ts, tq) || summary.Reads != quick.Reads || summary.Undet != quick.Undet ||
					!reflect.DeepEqual(summary.RegionReasons, quick.RegionReasons) || !reflect.DeepEqual(summary.Intervals, quick.Intervals) {
					t.Fatalf("tiles give another result: %+v against %+v in %v", a, b, regs)
				}
			}
			// depth of the same rules, base by base
			for k, f := range [2]Filter{a, b} {
				eo := ExportOpts{Files: []*BamFile{bf}, Regions: mergeRegions(regs), Site: 2, Filter: f, Threads: 2}
				var text bytes.Buffer
				eo.SiteOut = &text
				if err := Export(context.Background(), &eo); err != nil {
					t.Fatal(err)
				}
				var want bytes.Buffer
				for _, line := range strings.Split(tl["depth_"+trackNames[k]+".bedGraph"], "\n") {
					var name string
					var s, e, v int
					if n, _ := fmt.Sscanf(line, "%s\t%d\t%d\t%d", &name, &s, &e, &v); n < 4 {
						continue
					}
					for ; s < e; s++ {
						fmt.Fprintf(&want, "%s\t%d\t%d\n", name, s+1, v)
					}
				}
				if !bytes.Equal(text.Bytes(), want.Bytes()) {
					t.Fatalf("depth and track %s differ: %+v in %v", trackNames[k], f, regs)
				}
			}
		}
	}
	if differ < 500 {
		t.Fatalf("only %d intervals with differences", differ)
	}
}
