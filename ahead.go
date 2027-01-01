package main

// Reading ahead. A thread that waits for the disk does nothing else, and
// where a request takes long (network file systems, cloud volumes, hard disks;
// small targets all over the genome) the waiting is most of the time of a
// run whose data are not in memory yet. So the data the threads will need
// next are asked for in advance, many requests at a time: the rest of the task
// a thread is working on, and the tasks after it.
//
// They only go to the page cache of the operating system. The threads read
// the file as if nothing had happened, so that no result can depend on this,
// and it costs no memory of the process. Linux tells which data are in the
// page cache already, and fetches the others without anybody waiting for it
// (ahead_linux.go). Elsewhere some goroutines read them and throw them away;
// a read that took long turns this on, and requests that find everything in
// memory turn it off again.

import (
	"io"
	"os"
	"sync"
	"sync/atomic"
	"syscall"
	"time"
)

const (
	aheadReaders = 16       // requests at a time, where goroutines do the reading
	aheadPiece   = 1 << 20  // bytes of a request
	aheadTotal   = 32 << 20 // bytes asked for in advance, all threads together
	aheadLeast   = 2 << 20  // and for one thread at least
	aheadTasks   = 64       // tasks asked for in advance
)

// aheadOff switches the reading ahead off (DEPTHTRACE_NOAHEAD=1, for tests).
var aheadOff = getenv("NOAHEAD") != ""

// dataFile is a file with alignments.
type dataFile struct {
	*os.File
	raw syscall.RawConn
	// where the system does not tell what is in memory:
	slow  atomic.Bool  // reads have to wait for the disk
	quick atomic.Int32 // requests in a row that did not have to wait
	tests atomic.Int32 // see kept
	lost  atomic.Int32
	noUse atomic.Bool // the file system does not keep what has been read
}

func newDataFile(f *os.File) *dataFile {
	d := &dataFile{File: f}
	d.raw, _ = f.SyscallConn()
	return d
}

// waited tells from the time of a read whether it had to wait for the disk.
func waited(n int, t time.Duration) bool {
	return t > 200*time.Microsecond+time.Duration(n) // slower than 1 GB/s
}

// readHook replaces the reads of the file system in tests.
var readHook func(d *dataFile, b []byte, off int64) (int, error)

func (d *dataFile) read(b []byte, off int64) (int, error) {
	if readHook != nil {
		return readHook(d, b, off)
	}
	return d.File.ReadAt(b, off)
}

func (d *dataFile) ReadAt(b []byte, off int64) (int, error) {
	if d.slow.Load() {
		return d.read(b, off)
	}
	t := time.Now()
	n, err := d.read(b, off)
	if waited(n, time.Since(t)) {
		d.quick.Store(0)
		d.slow.Store(true)
	}
	return n, err
}

// want has the n bytes at off fetched if they are not in memory. It returns
// false, and does nothing, while too many requests wait and as long as reads
// are not known to be slow.
func (d *dataFile) want(off, n int64) bool {
	yes, known := d.inMemory(off)
	if yes && n > 4096 {
		yes, known = d.inMemory(off + n - 1)
	}
	if !known {
		return d.slow.Load() && !d.noUse.Load() && fetches.ask(d, off, n)
	}
	if !yes {
		d.willNeed(off, n)
		if prof.on {
			prof.ahead.Add(n)
		}
	}
	return true
}

type fetch struct {
	d      *dataFile
	off, n int64
}

// fetcher has the goroutines that do the reading.
type fetcher struct {
	mu      sync.Mutex
	ch      chan fetch
	readers int
	idle    atomic.Int32
	junk    []byte // where all of them put the data, as nobody looks at these
}

var fetches fetcher

// ask requests n bytes at off. It returns false, and does nothing, while too
// many requests wait.
func (p *fetcher) ask(d *dataFile, off, n int64) bool {
	p.mu.Lock()
	defer p.mu.Unlock()
	if p.ch == nil {
		p.ch, p.junk = make(chan fetch, 4*aheadReaders), make([]byte, aheadPiece)
	}
	select {
	case p.ch <- fetch{d, off, n}:
	default:
		return false
	}
	if p.readers < aheadReaders && int(p.idle.Load()) < len(p.ch) {
		p.readers++
		go p.run()
	}
	return true
}

// run serves requests until none has come for a while.
func (p *fetcher) run() {
	wait := time.NewTimer(time.Hour)
	for {
		p.idle.Add(1)
		wait.Reset(2 * time.Second)
		select {
		case q := <-p.ch:
			p.idle.Add(-1)
			q.d.fetch(q.off, p.junk[:q.n])
		case <-wait.C:
			p.mu.Lock()
			p.idle.Add(-1)
			if len(p.ch) == 0 {
				p.readers--
				p.mu.Unlock()
				return
			}
			p.mu.Unlock()
		}
	}
}

// fetch reads a piece of the file into the page cache, with one system call:
// between two of them it would have to wait for a free core. Errors do not
// matter here: whoever needs the data will meet them.
func (d *dataFile) fetch(off int64, buf []byte) {
	if !d.slow.Load() || d.noUse.Load() { // no longer
		return
	}
	t := time.Now()
	n, err := d.read(buf, off)
	if err != nil && err != io.EOF {
		return
	}
	d.kept(off, time.Since(t), buf)
	if prof.on {
		prof.ahead.Add(int64(n))
	}
	if waited(n, time.Since(t)) {
		d.quick.Store(0)
	} else if d.quick.Add(1) >= 8 {
		d.slow.Store(false)
	}
}

// kept reads the beginning of the first pieces once more: if that takes long
// again, the file system does not keep the data (FUSE with direct_io), and
// asking for them in advance would only double the work.
func (d *dataFile) kept(off int64, took time.Duration, buf []byte) {
	const tests = 4
	k := d.tests.Load()
	if k >= tests || took < 400*time.Microsecond || !d.tests.CompareAndSwap(k, k+1) {
		return
	}
	t := time.Now()
	d.read(buf[:min(len(buf), 512)], off)
	if t := time.Since(t); t > 200*time.Microsecond && t > took/4 && d.lost.Add(1) >= tests-1 {
		d.noUse.Store(true)
	}
}

// lookAhead asks for what one thread is going to read next.
type lookAhead struct {
	d  *dataFile
	to int64 // asked for up to here
}

// aheadEach is the share of one thread.
func aheadEach() int64 { return max(aheadTotal/int64(max(procsNow.Load(), 1)), aheadLeast) }

// at is called before n bytes are read at off; the thread will go on up to
// end.
func (a *lookAhead) at(d *dataFile, off, n, end int64) {
	next := off + n
	if d == nil || aheadOff || next >= end {
		return
	}
	each := aheadEach()
	if a.d != d || a.to < next || a.to > next+each { // somewhere else
		a.d, a.to = d, next
	}
	for to := min(end, next+each); a.to < to; {
		m := min(aheadPiece, to-a.to)
		if m < aheadPiece && to < end || !d.want(a.to, m) {
			return // later
		}
		a.to += m
	}
}

// tasksAhead asks for the data of the tasks after those that are begun.
type tasksAhead struct {
	mu    sync.Mutex
	parts func(i int, need func(bf *BamFile, ch []Chunk)) // what task i will read
	n     int
	next  int               // the first task nobody has asked for
	begun int               // tasks up to here have begun
	sizes [aheadTasks]int64 // bytes asked for, by task modulo aheadTasks
	sum   int64             // the same for the tasks not begun
	d     *dataFile         // where the last request ended
	end   int64
	// chunks asked for: alignments that cross the border of large bins of
	// the index are in the same few places for all tasks around
	seen map[fetch]struct{}
}

func newTasksAhead(n int, parts func(i int, need func(bf *BamFile, ch []Chunk))) *tasksAhead {
	return &tasksAhead{n: n, parts: parts, seen: map[fetch]struct{}{}}
}

// begin is called when a thread starts with task k.
func (a *tasksAhead) begin(k int) {
	if aheadOff || a.parts == nil {
		return
	}
	a.mu.Lock()
	defer a.mu.Unlock()
	for ; a.begun <= k; a.begun++ {
		if a.begun < a.next {
			a.sum -= a.sizes[a.begun%aheadTasks]
		}
	}
	a.next = max(a.next, a.begun)
	each := aheadEach()
	for a.next < a.n && a.next < a.begun+aheadTasks && a.sum < aheadTotal {
		size, full := int64(0), false
		a.parts(a.next, func(bf *BamFile, ch []Chunk) {
			for _, c := range ch {
				lo, hi := bf.fileRange(c)
				key := fetch{bf.f, lo, hi - lo}
				if _, ok := a.seen[key]; ok || full {
					continue
				}
				if len(a.seen) > 1<<13 {
					clear(a.seen)
				}
				a.seen[key] = struct{}{}
				if a.d == bf.f { // neighbours share the blocks at their border
					if lo < a.end && lo >= a.end-aheadPiece {
						lo = a.end
					}
				}
				for hi = min(hi, lo+each-size); lo < hi && !full; {
					m := min(aheadPiece, hi-lo)
					if !bf.f.want(lo, m) {
						full = true
						delete(a.seen, key)
						return
					}
					lo += m
					size += m
					a.d, a.end = bf.f, lo
				}
			}
		})
		if full {
			return // later; what this task has got already is in memory then
		}
		a.sizes[a.next%aheadTasks] = size
		a.sum += size
		a.next++
	}
}

// fileRange is the part of the file that holds a chunk.
func (bf *BamFile) fileRange(c Chunk) (lo, hi int64) {
	lo, hi = int64(c.Beg>>16), int64(c.End>>16)
	if bf.cram != nil {
		return bf.cram.fileRange(c)
	}
	if c.End&0xffff != 0 {
		hi += bgzfMaxBlock
	}
	return lo, min(hi, bf.Size)
}

// opener opens files in the background, before their turn comes: that takes
// some milliseconds of one core and, on a network, several round trips each.
type opener struct {
	res  []chan opened
	room chan struct{} // the files open and not used yet
	quit chan struct{}
	done []bool
}

type opened struct {
	bf  *BamFile
	err error
}

// openAhead starts to open the files, a few at a time.
func openAhead(paths []string) *opener {
	n := min(max(int(procsNow.Load()), 2), 8)
	o := &opener{res: make([]chan opened, len(paths)), room: make(chan struct{}, n), quit: make(chan struct{}), done: make([]bool, len(paths))}
	for i := range o.res {
		o.res[i] = make(chan opened, 1)
	}
	go func() {
		for i, p := range paths {
			select {
			case <-o.quit: // stop waits for the result
				o.res[i] <- opened{}
				continue
			default:
			}
			select {
			case <-o.quit:
				o.res[i] <- opened{}
				continue
			case o.room <- struct{}{}:
			}
			go func() {
				bf, err := OpenBam(p)
				o.res[i] <- opened{bf, err}
			}()
		}
	}()
	return o
}

// get returns file i, which the caller closes; to be called once for each.
func (o *opener) get(i int) (*BamFile, error) {
	r := <-o.res[i]
	<-o.room
	o.done[i] = true
	return r.bf, r.err
}

// stop closes the files that nobody asked for.
func (o *opener) stop() {
	close(o.quit)
	for i, done := range o.done {
		if !done {
			if r := <-o.res[i]; r.bf != nil {
				r.bf.Close()
			}
		}
	}
}
