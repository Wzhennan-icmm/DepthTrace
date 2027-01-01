package main

// The index of CRAM files (.crai) and everything that walks over the slices
// of a file. In memory the index has the form of a BAM index whose chunks are
// slices, see cramVoff.

import (
	"bufio"
	"bytes"
	"cmp"
	"compress/gzip"
	"context"
	"errors"
	"fmt"
	"io"
	"os"
	"slices"
	"sort"
	"sync"
	"time"
)

// craiEntry is a line of a .crai file: what a slice covers on one reference
// sequence (start is 1-based).
type craiEntry struct {
	tid         int32
	start, span int64
	cramSlice
}

// gunzipFile decompresses the contents of a gzip file (or returns them as
// they are if they are not compressed).
func gunzipFile(raw []byte) ([]byte, error) {
	if len(raw) < 2 || raw[0] != 0x1f || raw[1] != 0x8b {
		return raw, nil
	}
	// one member, as most programs write them: the last four bytes are the size
	if n := len(raw); n > 18 && n < 1<<30 {
		if size := int64(le32(raw[n-4:])); size > 0 && size < 1<<30 && size < int64(n)*1032 {
			if in, crc, ok := gzipBody(raw, int(size)); ok {
				out := make([]byte, window+size)[window:] // see infJob
				z, jobs := new(inflater), []infJob{{in: append(slices.Clip(in), make([]byte, inSlack)...)[:len(in)], out: out, crc: crc, check: true}}
				z.decode(jobs)
				if jobs[0].err == nil {
					return out, nil
				}
			}
		}
	}
	z, err := gzip.NewReader(bytes.NewReader(raw))
	if err != nil {
		return nil, err
	}
	return io.ReadAll(z)
}

// readCrai reads a .crai file.
func (bf *BamFile) readCrai(path string) (*Index, error) {
	raw, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	b, err := gunzipFile(raw)
	if err != nil {
		return nil, fmt.Errorf("索引文件损坏或没有写完（%v）", err)
	}
	own := bytes.Contains(raw[:min(len(raw), 256)], []byte(spansChecked))
	errForm := errors.New("索引的格式不正确")
	es := make([]craiEntry, 0, len(b)/24)
	for len(b) > 0 {
		var v [6]int64
		p, neg := 0, false
		if b[0] == '\n' || b[0] == '\r' {
			b = b[1:]
			continue
		}
		for i := range v {
			q := p
			if neg = p < len(b) && b[p] == '-'; neg {
				p++
				q++
			}
			for ; p < len(b) && b[p]-'0' < 10; p++ {
				v[i] = v[i]*10 + int64(b[p]-'0')
			}
			if p == q || p-q > 18 || i < 5 && (p == len(b) || b[p] != '\t') {
				return nil, errForm
			}
			if neg {
				v[i] = -v[i]
			}
			if i < 5 {
				p++
			}
		}
		if p < len(b) && b[p] == '\t' { // more columns are allowed
			if k := bytes.IndexByte(b[p:], '\n'); k >= 0 {
				p += k
			} else {
				p = len(b)
			}
		}
		if p < len(b) && b[p] != '\n' && b[p] != '\r' {
			return nil, errForm
		}
		b = b[p:]
		if v[0] < -1 || v[0] >= int64(len(bf.Refs)) {
			return nil, errors.New("索引与 CRAM 的参考序列不一致，可能不是这个文件的索引")
		}
		if v[3] < 0 || v[4] < 0 || v[5] < 0 || v[4] > 1<<31-1 || v[5] > 1<<31-1 {
			return nil, errForm
		}
		e := craiEntry{int32(v[0]), v[1], v[2], cramSlice{v[3], int32(v[4]), int32(v[5])}}
		if e.addr()+int64(e.size) > bf.Size {
			return nil, bf.beyond()
		}
		es = append(es, e)
	}
	ix := bf.craiIndex(es)
	ix.ownSpans = own
	return ix, nil
}

// craiRange is what a query needs of a line: what the slice covers on the
// sequence (0-based), and where it is.
type craiRange struct {
	beg, end int64
	most     int64 // the end of those before it and this one
	chunk    Chunk // up to the next slice, so that a query gives them in one piece
}

// craiOrder is the order of the lines of a sorted file.
func craiOrder(a, b craiEntry) int {
	return cmp.Or(cmp.Compare(a.addr(), b.addr()), cmp.Compare(uint32(a.tid), uint32(b.tid)), cmp.Compare(a.start, b.start))
}

// craiIndex makes an index of the entries.
func (bf *BamFile) craiIndex(es []craiEntry) *Index {
	ix := &Index{Kind: "CRAI", MinShift: 14, Depth: 5, Refs: make([]RefIndex, len(bf.Refs)), crai: es}
	if !slices.IsSortedFunc(es, craiOrder) {
		es = slices.Clone(es)
		slices.SortStableFunc(es, craiOrder)
	}
	count := make([]int, len(bf.Refs))
	for i := range es {
		if t := es[i].tid; t >= 0 {
			count[t]++
		}
	}
	for t, n := range count {
		if n > 0 {
			ix.Refs[t].slices = make([]craiRange, 0, n)
		}
	}
	next := 0 // the first entry of the slice behind that of entry i
	for i, e := range es {
		for next < len(es) && es[next].addr() <= e.addr() {
			next++
		}
		if e.tid < 0 {
			continue
		}
		end := e.addr() + int64(e.size)
		if next < len(es) {
			end = max(end, es[next].addr())
		}
		r := craiRange{beg: max(e.start-1, 0), chunk: Chunk{cramVoff(es[i].addr(), 0), cramVoff(end, 0)}}
		r.end = max(e.start-1+e.span, r.beg+1)
		ri := &ix.Refs[e.tid]
		r.most = r.end
		if n := len(ri.slices); n > 0 {
			r.most = max(r.end, ri.slices[n-1].most)
		}
		ri.slices = append(ri.slices, r)
	}
	return ix
}

// querySlices is Query for a CRAI index.
func (ri *RefIndex) querySlices(beg, end int64) (out []Chunk) {
	rs := ri.slices
	for i := sort.Search(len(rs), func(i int) bool { return rs[i].most > beg }); i < len(rs) && rs[i].beg < end; i++ {
		if r := &rs[i]; r.end <= beg {
			continue
		} else if n := len(out); n > 0 && r.chunk.Beg <= out[n-1].End {
			out[n-1].End = max(out[n-1].End, r.chunk.End)
		} else {
			out = append(out, r.chunk)
		}
	}
	return
}

// setSlices tells the file where its slices are, in file order; a slice with
// several reference sequences may be named several times.
func (c *cramFile) setSlices(sl []cramSlice) {
	sl = slices.CompactFunc(sl, func(a, b cramSlice) bool { return a.addr() == b.addr() })
	c.mu.Lock()
	c.slices = slices.Clip(sl)
	c.mu.Unlock()
}

// spansChecked is a remark in the gzip header of .crai files that this program
// has made for files whose slice headers cannot be trusted, see shortSpans.
const spansChecked = "depthtrace: spans from the alignments"

// writeCrai writes the index as samtools does.
func (ix *Index) writeCrai(w io.Writer) error {
	z := gzip.NewWriter(w)
	if ix.ownSpans {
		z.Comment = spansChecked
	}
	b := bufio.NewWriter(z)
	for _, e := range ix.crai {
		fmt.Fprintf(b, "%d\t%d\t%d\t%d\t%d\t%d\n", e.tid, e.start, e.span, e.cont, e.rel, e.size)
	}
	if err := b.Flush(); err != nil {
		return err
	}
	return z.Close()
}

// eachContainer calls fn with every container that holds records, from file
// offset off on.
func (c *cramFile) eachContainer(off int64, fn func(h *cramCont) (bool, error)) error {
	for off < c.bf.Size {
		h, err := c.header(off)
		if err != nil {
			return err
		}
		if h.nrec > 0 {
			if more, err := fn(h); err != nil || !more {
				return err
			}
		}
		off = h.next
	}
	return nil
}

var errUnsorted = errors.New("CRAM 未按坐标排序（请先 samtools sort）")

// buildCrai lists the slices of the file. Their headers tell what they
// cover; only slices with several reference sequences have to be decoded. With
// all the headers are not relied on.
func (bf *BamFile) buildCrai(ctx context.Context, threads int, prog *Progress, all bool) (*Index, error) {
	c := bf.cram
	if all {
		c.ownSpans.Store(true)
	}
	if prog != nil {
		prog.setTotal(bf.Size)
	}
	type part struct {
		es  []craiEntry
		err error
	}
	var parts []*part
	var wg sync.WaitGroup
	sem := make(chan struct{}, max(threads, 1))
	last := c.first
	err := c.eachContainer(c.first, func(h *cramCont) (bool, error) {
		if err := ctx.Err(); err != nil {
			return false, err
		}
		for _, s := range h.slicesOf() {
			p := new(part)
			parts = append(parts, p)
			if h.tid == -1 || h.tid != -2 && !all {
				sh, err := c.sliceHead(h, s)
				if err != nil {
					return false, err
				}
				short, err := c.shortSpans(h, sh)
				if err != nil {
					return false, err
				}
				if short {
					c.ownSpans.Store(true)
				} else if sh.tid != -2 {
					p.es = []craiEntry{{sh.tid, sh.start, sh.span, s}}
					continue
				}
			}
			sem <- struct{}{}
			wg.Add(1)
			go func() {
				defer func() { <-sem; wg.Done() }()
				p.es, p.err = c.spansOf(s)
			}()
		}
		if prog != nil {
			prog.add(h.next - last)
		}
		last = h.next
		return true, nil
	})
	wg.Wait()
	if err != nil {
		return nil, err
	}
	var es []craiEntry
	for _, p := range parts {
		if p.err != nil {
			return nil, p.err
		}
		es = append(es, p.es...)
	}
	// the file must be sorted: positions do not go back on a sequence, and a
	// sequence does not come again
	tid, pos := int32(0), int64(0)
	for _, e := range es {
		t := e.tid
		if t < 0 {
			t = int32(len(bf.Refs))
		}
		if t < tid || t == tid && e.tid >= 0 && e.start < pos {
			return nil, errUnsorted
		}
		tid, pos = t, e.start
	}
	c.setSlices(cramSlicesOf(es))
	ix := bf.craiIndex(es)
	ix.ownSpans, ix.exact = c.ownSpans.Load(), all
	return ix, nil
}

// sliceHead is what the header of a slice says.
type sliceHead struct {
	tid         int32
	start, span int64
	embedded    bool // the slice holds its reference sequence
}

// sliceHead reads the header of a slice.
func (c *cramFile) sliceHead(h *cramCont, s cramSlice) (sh sliceHead, err error) {
	b := make([]byte, min(int(s.size), 4096))
	at := h.data + int64(s.rel)
	if _, err = c.bf.f.ReadAt(b, at); err != nil {
		return
	}
	r := &crBuf{b: b}
	method, kind := r.u8(), r.u8()
	r.itf8()
	r.itf8()
	r.itf8()
	if method != 0 { // compressed: no program does that
		return sh, c.damaged(at)
	}
	sh.tid, sh.start, sh.span = r.itf8(), int64(r.itf8()), int64(r.itf8())
	r.itf8() // records
	if c.major >= 3 {
		r.ltf8()
	} else {
		r.itf8()
	}
	r.itf8() // blocks
	if k := r.itf8(); k >= 0 && int(k) < len(b) {
		for ; k > 0; k-- {
			r.itf8()
		}
		sh.embedded = r.itf8() >= 0
	} else {
		r.bad = true
	}
	if r.bad || kind != 2 || sh.tid < -2 || int(sh.tid) >= len(c.bf.Refs) {
		err = c.damaged(at)
	}
	return
}

// shortSpans tells whether the header of a slice may claim less than the
// slice covers: samtools makes that mistake where it derives the reference
// from the MD tags of spliced reads (embed_ref=2 in htslib up to 1.23, or no
// reference given), as it takes the introns for nothing.
func (c *cramFile) shortSpans(h *cramCont, sh sliceHead) (bool, error) {
	if !sh.embedded || sh.tid < 0 {
		return false, nil
	}
	h, err := c.container(h.off)
	return err == nil && h.comp.ser[dsRS] != nil, err
}

// spansOf decodes a slice and returns an entry for each of its reference
// sequences.
func (c *cramFile) spansOf(s cramSlice) (es []craiEntry, err error) {
	d, err := c.decode(s, 0, nil)
	if err != nil {
		return nil, err
	}
	if d.unsorted {
		return nil, errUnsorted
	}
	return d.spans(s), nil
}

// spans returns what the alignments of a slice cover on each of its
// sequences.
func (d *cramSliceData) spans(s cramSlice) (es []craiEntry) {
	end := int64(0)
	for i := 0; i < d.n(); i++ {
		rec := d.mem[d.at[i]+4 : d.at[i+1]]
		tid, pos := int32(le32(rec)), int64(int32(le32(rec[4:])))+1
		e := pos
		if cig, ok := recordCigar(rec); ok && le16(rec[14:])&fUnmapped == 0 {
			e = max(pos, pos-1+cigarRefLen(cig))
		}
		if k := len(es); k == 0 || es[k-1].tid != tid {
			es = append(es, craiEntry{tid, pos, 0, s})
			end = e
		}
		end = max(end, e)
		es[len(es)-1].span = end - es[len(es)-1].start + 1
	}
	return es
}

// --------------------------------------------------------------- reading

// sliceIter walks over the slices from a virtual offset on.
type sliceIter struct {
	c    *cramFile
	list []cramSlice // the rest, if there is an index
	next int64       // otherwise the next container
	open bool
}

func (c *cramFile) iter(voff uint64) *sliceIter {
	off := int64(voff >> 16)
	c.mu.Lock()
	sl := c.slices
	c.mu.Unlock()
	if sl == nil {
		return &sliceIter{c: c, next: off, open: true}
	}
	i := sort.Search(len(sl), func(i int) bool { return sl[i].addr()+int64(sl[i].size) > off })
	return &sliceIter{c: c, list: sl[i:]}
}

// cramHeadLen is more than the header of a container needs.
const cramHeadLen = 1 << 10

// fileLen is the length of the part of the file from the beginning of the
// container to the end of the slice, at most.
func (s cramSlice) fileLen() int64 { return int64(s.rel) + int64(s.size) + cramHeadLen }

// fileRange is the part of the file that holds a chunk.
func (c *cramFile) fileRange(ch Chunk) (lo, hi int64) {
	lo, hi = int64(ch.Beg>>16), min(int64(ch.End>>16)+cramHeadLen, c.bf.Size)
	c.mu.Lock()
	sl := c.slices
	c.mu.Unlock()
	if i := sort.Search(len(sl), func(i int) bool { return sl[i].addr()+int64(sl[i].size) > lo }); i < len(sl) {
		lo = min(lo, sl[i].cont)
	}
	return lo, hi
}

func (it *sliceIter) step() (s cramSlice, ok bool, err error) {
	for len(it.list) == 0 {
		if !it.open || it.next >= it.c.bf.Size {
			return s, false, nil
		}
		h, err := it.c.header(it.next)
		if err != nil {
			return s, false, err
		}
		it.list, it.next = h.slicesOf(), h.next
	}
	s = it.list[0]
	it.list = it.list[1:]
	return s, true, nil
}

// cramSlices calls fn with the decoded slices between two virtual offsets
// and the range of their records to use. They are valid only during the call.
func (r *recordReader) cramSlices(beg, end uint64, fn func(d *cramSliceData, lo, hi int) (bool, error)) error {
	it := r.file.cram.iter(beg)
	defer r.next.drop()
	s, ok, err := it.step()
	for first := true; ok && err == nil; first = false {
		next, more, nerr := it.step()
		if cramVoff(s.addr(), 0) >= end {
			return nil
		}
		if more && cramVoff(next.addr(), 0) >= end {
			more = false
		}
		if !it.open {
			r.br.look.at(r.file.f, s.cont, s.fileLen(), int64(end>>16)+cramHeadLen)
		}
		var after *cramSlice
		if more {
			after = &next
		}
		if goOn, err := r.cramSlice(s, beg, end, first, after, fn); err != nil || !goOn {
			return err
		}
		if !more {
			return nerr
		}
		s, err = next, nerr
	}
	return err
}

// cramSlice does one slice of cramSlices; next is the one after it, if any.
func (r *recordReader) cramSlice(s cramSlice, beg, end uint64, first bool, next *cramSlice, fn func(d *cramSliceData, lo, hi int) (bool, error)) (bool, error) {
	c, last, need := r.file.cram, next == nil, r.need
	if need&cnName != 0 {
		need |= cnPair // all names are more than some
	}
	decode := func(old *cramSliceData) (*cramSliceData, error) { return r.next.decode(c, s, need, old, next) }
	var d *cramSliceData
	var err error
	var t0 time.Time
	if prof.on {
		t0 = time.Now()
	}
	made := true
	if shared, once := r.sharedSlice(s.addr(), first, last); shared {
		var e *sliceEntry
		if e, made, err = c.shared(s, need, once, decode); err != nil {
			return false, err
		}
		defer cramSliceCache.release(e)
		d = e.d
	} else {
		if d, err = decode(r.slice); err != nil {
			return false, err
		}
		r.slice = d
	}
	if prof.on && r.track {
		if made {
			r.blocks++
			r.comp += int64(s.size)
			r.br.phys += int64(s.size)
			r.uncomp += int64(len(d.mem))
			prof.noteBlock(r.file, s.addr())
		} else {
			r.hits++
		}
		r.tInflate += int64(time.Since(t0))
	}
	if d.unsorted {
		return false, errUnsorted
	}
	if r.lines != nil {
		if err := c.agrees(r.lines, d); err != nil {
			return false, err
		}
	}
	r.addr = d.addr
	r.bytesRead += int64(s.size)
	index := func(v uint64) int {
		if v <= cramVoff(d.addr, 0) {
			return 0
		}
		if v>>16 >= uint64(d.next) {
			return d.n()
		}
		return min(int(int64(v>>16)-d.addr)<<16|int(v&0xffff), d.n())
	}
	if lo, hi := index(beg), index(end); lo < hi {
		return fn(d, lo, hi)
	}
	return true, nil
}

// sharedSlice tells whether a slice should go through the cache, because a
// neighbouring task needs it as well (or, in the viewer, always), and whether
// nobody will need it after this task.
func (r *recordReader) sharedSlice(addr int64, first, last bool) (shared, once bool) {
	if cacheAll && !r.bulk {
		return true, false
	}
	if r.share == nil { // not known
		return first || last, first != last
	}
	once = true
	for _, c := range r.share {
		if addr >= c.lo && addr < c.hi-1 { // hi is behind the address where the next slice begins
			shared = true
			once = once && !c.after
		}
	}
	return
}

// scanCram is scan for CRAM files.
func (r *recordReader) scanCram(beg, end uint64, fn func(rec []byte, voff uint64) bool) error {
	return r.cramSlices(beg, end, func(d *cramSliceData, lo, hi int) (bool, error) {
		for i := lo; i < hi; i++ {
			q := d.at[i+1]
			if !fn(d.mem[d.at[i]+4:q:q], cramVoff(d.addr, i)) {
				return false, nil
			}
		}
		return true, nil
	})
}

// batchesCram is batches for CRAM files.
func (r *recordReader) batchesCram(beg, end uint64, parse func(mem []byte, p, n, stop int) (int, bool, error)) error {
	return r.cramSlices(beg, end, func(d *cramSliceData, lo, hi int) (bool, error) {
		stop := int(^uint(0) >> 1)
		if hi < d.n() {
			stop = int(d.at[hi])
		}
		p, more, err := parse(d.mem, int(d.at[lo]), len(d.mem), stop)
		if err == nil && more && p != len(d.mem) {
			err = errCramData
		}
		return more, err
	})
}

// sliceCache keeps decoded slices: the ones two tasks need and, in the
// viewer, those of the regions looked at last.
type sliceCache struct {
	mu    sync.Mutex
	m     map[sliceKey]*sliceEntry
	order []*sliceEntry // least recently used first
	bytes int64
	limit int64
	free  []*cramSliceData // memory to use again
}

type sliceKey struct {
	file uint64
	addr int64
}

type sliceEntry struct {
	key   sliceKey
	need  cramNeed
	d     *cramSliceData
	err   error
	done  chan struct{}
	size  int64
	users int // those who read it, and the cache
}

var cramSliceCache = &sliceCache{m: map[sliceKey]*sliceEntry{}, limit: 128 << 20}

// shared returns a decoded slice from the cache, or decodes it for everybody
// who waits for it (made). It has to be released after use. With once the
// caller is the last one to need what the cache has.
func (c *cramFile) shared(s cramSlice, need cramNeed, once bool, decode func(old *cramSliceData) (*cramSliceData, error)) (e *sliceEntry, made bool, err error) {
	sc := cramSliceCache
	k := sliceKey{c.bf.ID, s.addr()}
	sc.mu.Lock()
	if e := sc.m[k]; e != nil && e.need&need == need {
		e.users++
		for i, x := range sc.order {
			if x == e {
				sc.order = append(append(sc.order[:i:i], sc.order[i+1:]...), e)
				if once {
					sc.evict(len(sc.order) - 1)
				}
				break
			}
		}
		sc.mu.Unlock()
		<-e.done
		if e.err != nil {
			sc.release(e)
			return nil, false, e.err
		}
		return e, false, nil
	}
	e = &sliceEntry{key: k, need: need, done: make(chan struct{}), users: 2}
	sc.m[k] = e
	var old *cramSliceData
	if n := len(sc.free); n > 0 {
		old, sc.free = sc.free[n-1], sc.free[:n-1]
	}
	sc.mu.Unlock()
	e.d, e.err = decode(old)
	close(e.done)
	sc.mu.Lock()
	defer sc.mu.Unlock()
	if e.err != nil { // the reference may be given later
		if sc.m[k] == e {
			delete(sc.m, k)
		}
		return nil, true, e.err
	}
	e.size = int64(cap(e.d.mem)) + 4*int64(cap(e.d.at))
	sc.order = append(sc.order, e)
	sc.bytes += e.size
	for sc.bytes > sc.limit && len(sc.order) > 1 {
		sc.evict(0)
	}
	return e, true, nil
}

// evict takes entry i out of the cache.
func (sc *sliceCache) evict(i int) {
	e := sc.order[i]
	sc.order = append(sc.order[:i:i], sc.order[i+1:]...)
	sc.bytes -= e.size
	if sc.m[e.key] == e {
		delete(sc.m, e.key)
	}
	sc.unref(e)
}

// unref keeps the memory of a slice that nobody uses any more for the next.
func (sc *sliceCache) unref(e *sliceEntry) {
	if e.users--; e.users == 0 && e.d != nil && len(sc.free) < 4 {
		sc.free = append(sc.free, e.d)
	}
}

func (sc *sliceCache) release(e *sliceEntry) {
	sc.mu.Lock()
	sc.unref(e)
	sc.mu.Unlock()
}

// drop forgets the slices of a file.
func (sc *sliceCache) drop(file uint64) {
	sc.mu.Lock()
	defer sc.mu.Unlock()
	for i := len(sc.order) - 1; i >= 0; i-- {
		if sc.order[i].key.file == file {
			sc.evict(i)
		}
	}
	if len(sc.order) == 0 {
		sc.free = nil
	}
}

// cramScanAll is parallelScan for CRAM files.
func (bf *BamFile) cramScanAll(ctx context.Context, start uint64, threads int, prog *Progress, need cramNeed,
	fn func(rec []byte, beg, end uint64) bool) error {
	type job struct {
		s    cramSlice
		d    *cramSliceData
		err  error
		done chan struct{}
	}
	ctx, cancel := context.WithCancel(ctx)
	defer cancel()
	threads = max(threads, 1)
	work, order := make(chan *job, threads), make(chan *job, threads)
	free := make(chan *cramSliceData, threads) // memory to use again
	var ierr error
	go func() {
		defer close(work)
		defer close(order)
		it := bf.cram.iter(start)
		var look lookAhead
		for {
			s, ok, err := it.step()
			if err != nil {
				ierr = err // read after order is closed
				return
			}
			if !ok {
				return
			}
			look.at(bf.f, s.cont, s.fileLen(), bf.Size)
			j := &job{s: s, done: make(chan struct{})}
			for _, ch := range []chan *job{order, work} {
				select {
				case ch <- j:
				case <-ctx.Done():
					return
				}
			}
		}
	}()
	for i := 0; i < threads; i++ {
		go func() {
			for j := range work {
				var old *cramSliceData
				select {
				case old = <-free:
				default:
				}
				j.d, j.err = bf.cram.decode(j.s, need, old)
				close(j.done)
			}
		}()
	}
	for j := range order {
		select {
		case <-j.done:
		case <-ctx.Done():
			return ctx.Err()
		}
		if j.err != nil {
			return j.err
		}
		for i := 0; i < j.d.n(); i++ {
			q := j.d.at[i+1]
			e := cramVoff(j.d.addr, i+1)
			if i+1 == j.d.n() {
				e = cramVoff(j.d.next, 0)
			}
			if !fn(j.d.mem[j.d.at[i]+4:q:q], cramVoff(j.d.addr, i), e) {
				return nil
			}
		}
		select {
		case free <- j.d:
		default:
		}
		if prog != nil {
			prog.add(int64(j.s.size))
		}
	}
	if ierr != nil {
		return ierr
	}
	return ctx.Err()
}
