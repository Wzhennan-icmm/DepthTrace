package main

import (
	"context"
	"fmt"
	"math/rand"
	"sync"
	"sync/atomic"
	"testing"
	"time"
)

// slowDisk imitates a disk where every request takes a while, any number of
// them at a time, and a page cache: what has been read once is quick.
type slowDisk struct {
	mu    sync.Mutex
	pages map[int64]chan struct{} // closed: in memory
	wait  time.Duration
	keeps bool // the page cache works
	loads atomic.Int64
}

const slowPage = 16 << 10

func (s *slowDisk) read(d *dataFile, b []byte, off int64) (int, error) {
	var mine []int64
	var others []chan struct{}
	s.mu.Lock()
	for p := off / slowPage; p*slowPage < off+int64(len(b)) && p*slowPage < off+1<<30; p++ {
		if c := s.pages[p]; c == nil || !s.keeps {
			mine = append(mine, p)
			if s.keeps {
				s.pages[p] = make(chan struct{})
			}
		} else {
			others = append(others, c)
		}
	}
	s.mu.Unlock()
	if len(mine) > 0 {
		s.loads.Add(1)
		time.Sleep(s.wait)
		s.mu.Lock()
		if s.keeps {
			for _, p := range mine {
				close(s.pages[p])
			}
		}
		s.mu.Unlock()
	}
	for _, c := range others {
		<-c
	}
	return d.File.ReadAt(b, off)
}

// The depth is the same however the data come from the disk, and with many
// small targets, or one long region, the threads wait much less when the
// data are asked for in advance.
func TestReadAhead(t *testing.T) {
	r := rand.New(rand.NewSource(5))
	bf := randomBAM(t, r, []int64{3_000_000, 5000}, 60000, false)
	defer func() { readHook, aheadOff = nil, false; setProcs(procs0) }()
	run := func(segs []*Segment, off bool, disk *slowDisk, threads int) time.Duration {
		aheadOff, readHook = off, nil
		if disk != nil {
			disk.pages = map[int64]chan struct{}{}
			readHook = disk.read
		}
		bf.f.slow.Store(false)
		setProcs(threads)
		t0 := time.Now()
		if err := bf.Compute(context.Background(), segs, Filter{Excl: 1796}, threads, nil); err != nil {
			t.Fatal(err)
		}
		return time.Since(t0)
	}
	for name, segs := range map[string]func() []*Segment{
		"targets": func() (s []*Segment) {
			for i := int64(0); i < 100; i++ {
				s = append(s, NewSegment(0, 1000+i*29000, 1300+i*29000, 1, 0, true))
			}
			return
		},
		"region": func() []*Segment { return []*Segment{NewSegment(0, 0, 3_000_000, 1000, 0, true)} },
	} {
		sum := func(segs []*Segment) (s string) {
			for _, x := range segs {
				s += fmt.Sprint(x.Reads, x.Hist, x.Units[0], x.Units[len(x.Units)/2])
			}
			return
		}
		plain := segs()
		run(plain, true, nil, 1)
		want := sum(plain)
		for _, threads := range []int{1, 3} {
			// the time is that of waiting: what the work itself takes on this
			// computer is subtracted; other programs may disturb one attempt
			for try := 1; ; try++ {
				work := run(segs(), true, nil, threads)
				var waits [2]time.Duration
				var loads [2]int64
				for k := range waits {
					disk := &slowDisk{wait: 10 * time.Millisecond, keeps: true}
					s := segs()
					waits[k] = run(s, k == 0, disk, threads) - work
					loads[k] = disk.loads.Load()
					if sum(s) != want {
						t.Fatalf("%s, %d threads: the depth depends on how the file is read", name, threads)
					}
				}
				t.Logf("%s, %d threads: work %v, waiting %v, with reading ahead %v (%d and %d requests)", name, threads, work.Round(time.Millisecond),
					waits[0].Round(time.Millisecond), waits[1].Round(time.Millisecond), loads[0], loads[1])
				if threads > 1 || waits[1] < waits[0]*2/3 {
					break
				}
				if try == 4 {
					t.Errorf("%s: waited %v without reading ahead, %v with it", name, waits[0], waits[1])
					break
				}
			}
		}
	}
	// a file system that keeps nothing: given up after a few requests
	bf.f.noUse.Store(false)
	bf.f.tests.Store(0)
	bf.f.lost.Store(0)
	var n [2]int64
	for k := range n {
		disk := &slowDisk{wait: 2 * time.Millisecond}
		run([]*Segment{NewSegment(0, 0, 3_000_000, 1000, 0, true)}, k == 0, disk, 1)
		n[k] = disk.loads.Load()
	}
	if !bf.f.noUse.Load() || n[1] > n[0]+40 {
		t.Errorf("a file system without a page cache: %d requests, %d with reading ahead, given up: %v", n[0], n[1], bf.f.noUse.Load())
	}
}

// Requests that wait when the file is closed do no harm.
func TestReadAheadClosed(t *testing.T) {
	r := rand.New(rand.NewSource(6))
	defer func() { readHook = nil }()
	bf := randomBAM(t, r, []int64{200_000}, 3000, false)
	disk := &slowDisk{wait: time.Millisecond, keeps: true, pages: map[int64]chan struct{}{}}
	readHook = disk.read
	bf.f.slow.Store(true)
	for off := int64(0); off < bf.Size; off += 4096 {
		bf.f.want(off, 4096)
	}
	bf.Close()
	time.Sleep(20 * time.Millisecond)
}
