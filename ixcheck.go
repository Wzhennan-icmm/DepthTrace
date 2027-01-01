package main

// Does an index file list everything that is in its data file? An index with
// a line or a bin missing still looks right, and the reads it should have led
// to would be missing from every result without a message. So index files are
// compared with the data before they are used. One that does not fit is
// neither used nor changed: the index is then made from the data itself.

import (
	"cmp"
	"errors"
	"fmt"
	"iter"
	"runtime"
	"slices"
	"sync"
	"sync/atomic"
	"time"
)

// errCutShort is for an index that knows of data behind the end of the file.
var errCutShort = errors.New("索引列出的数据超出文件末尾，文件末尾也没有结束标记：数据文件很可能没有下载或复制完整。" +
	"请重新获取该文件；如果确认文件完整，请删除旧索引后重试")

// inParallel calls fn(i) for i < n on several goroutines and returns the
// first error by index.
func inParallel(n, workers int, fn func(i int) error) error {
	workers = min(workers, n)
	if workers <= 1 {
		for i := 0; i < n; i++ {
			if err := fn(i); err != nil {
				return err
			}
		}
		return nil
	}
	var next atomic.Int64
	var mu sync.Mutex
	var wg sync.WaitGroup
	at, first := n, error(nil)
	for w := 0; w < workers; w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for {
				i := int(next.Add(1)) - 1
				if i >= n {
					return
				}
				if err := fn(i); err != nil {
					mu.Lock()
					if i < at {
						at, first = i, err
					}
					mu.Unlock()
					next.Store(int64(n))
					return
				}
			}
		}()
	}
	wg.Wait()
	return first
}

// place names a stretch of a reference sequence (start is 1-based).
func (bf *BamFile) place(tid int32, start, span int64) string {
	if tid < 0 || int(tid) >= len(bf.Refs) {
		return "未比对的 reads"
	}
	return fmt.Sprintf("%s:%s-%s", bf.Refs[tid].Name, fmtIntG(float64(max(start, 1))), fmtIntG(float64(max(start+span-1, start, 1))))
}

// -------------------------------------------------------------------- CRAM

// checkCrai compares the lines of a .crai file with the file. Every slice
// with alignments must have a line for each of its sequences.
//
// The headers of all containers would tell, but reading them takes long on a
// slow disk. In most files every container holds one slice, and then the
// index alone shows whether a container is missing: each one ends where the
// next begins (inLine). What it cannot show is a slice that holds several
// sequences of which some lines are missing. As the file is sorted, that can
// only be where the sequence changes from one slice to the next, or in the
// last one: these slices are looked at, and a number of others. If anything
// is unusual, all headers are read (walk).
//
// What the lines say about the ranges is compared with the headers of all
// slices if that is quick; else later, for those a run has to do with, see
// proof.go.
func (c *cramFile) checkCrai(ix *Index) error {
	x := &craiCheck{c: c, craiLines: newCraiLines(ix.crai)}
	all, n := x.es, x.n()
	// the file is sorted: neither sequence nor position goes back
	for i := range all {
		e := &all[i]
		if i > 0 && (uint32(e.tid) < uint32(all[i-1].tid) || e.tid >= 0 && e.tid == all[i-1].tid && e.start < all[i-1].start) ||
			e.tid >= 0 && (e.start < 1 || e.start > c.bf.Refs[e.tid].Len) {
			return fmt.Errorf("索引内部不一致（%s）", c.bf.place(e.tid, e.start, e.span))
		}
	}
	ix.lines = x.craiLines
	if x.inLine() {
		// the slices to look at
		var look, rest []int
		sl := x.of
		var rels []int32
		for i := 0; i < n; i++ {
			rels = append(rels, sl(i)[0].rel)
		}
		slices.Sort(rels)
		usual := 4*int64(rels[n/2]) + 4096
		step := max(n/craiSample, 1)
		for i := 0; i < n; i++ {
			l := sl(i)
			if i%step == 0 || i == n-1 || len(l) > 1 || l[0].tid != sl(i + 1)[0].tid || i > 0 && l[0].tid != sl(i - 1)[0].tid ||
				int64(l[0].rel) > usual { // may be a second slice
				look = append(look, i)
			} else {
				rest = append(rest, i)
			}
		}
		t0 := time.Now()
		if ok, err := x.look(look); err != nil {
			return err
		} else if ok {
			if per := time.Since(t0) / time.Duration(len(look)); time.Duration(len(rest))*per < craiQuick {
				if ok, err := x.look(rest); err != nil {
					return err
				} else if !ok {
					return x.whole(ix)
				}
			}
			return x.spans(ix)
		}
	}
	return x.whole(ix)
}

// whole compares the index with the headers of all containers.
func (x *craiCheck) whole(ix *Index) error {
	if err := x.walk(); err != nil {
		return err
	}
	return x.spans(ix)
}

// spans replaces the spans of an index if the headers they come from cannot
// be trusted. The slices have to be decoded for that, which an index made by
// this program has already done.
func (x *craiCheck) spans(ix *Index) error {
	c := x.c
	if !x.short.Load() {
		return nil
	}
	c.ownSpans.Store(true)
	if ix.ownSpans {
		return nil
	}
	n := len(x.at) - 1
	own := make([][]craiEntry, n)
	var changed atomic.Bool
	if err := inParallel(n, runtime.GOMAXPROCS(0), func(i int) error {
		ls := x.es[x.at[i]:x.at[i+1]]
		if own[i] = ls; ls[0].tid < 0 {
			return nil
		}
		h, err := c.container(ls[0].cont)
		if err != nil {
			return err
		}
		if h.comp.ser[dsRS] == nil {
			return nil
		}
		es, err := c.spansOf(ls[0].cramSlice)
		if err != nil {
			return err
		}
		x.note(i)
		if !slices.Equal(es, ls) {
			own[i] = es
			changed.Store(true)
		}
		return nil
	}); err != nil {
		return err
	}
	if changed.Load() {
		*ix = *c.bf.craiIndex(slices.Concat(own...))
		ix.ownSpans = true
		ix.lines = newCraiLines(ix.crai)
		for i := range x.seen {
			ix.lines.seen[i].Store(x.seen[i].Load())
		}
	}
	return nil
}

const (
	craiSample  = 64 // slices looked at in any case
	craiWorkers = 8  // they wait for the disk, not for the processor
	craiQuick   = 20 * time.Millisecond
)

// craiCheck is the comparison of an index with its file.
type craiCheck struct {
	c *cramFile
	*craiLines

	mu      sync.Mutex
	missing int // slices with missing lines
	where   string
	first   int
	short   atomic.Bool // there are slices whose headers may claim too little
}

// inLine tells whether the slices of the index, each in a container of its
// own, follow each other without room for another container.
func (x *craiCheck) inLine() bool {
	c := x.c
	n := len(x.at) - 1
	if n == 0 || c.major < 3 || !c.bf.hasEOF() {
		return false
	}
	// a place in the index does not count the header of the container: that is
	// the difference to the next container. Its size varies less than any
	// container with a slice takes.
	const least, most, eof = 17, 64, 38
	next := c.first
	for i := 0; i < n; i++ {
		e := &x.es[x.at[i]]
		if i == 0 && e.cont != next || i > 0 && (e.cont < next+least || e.cont > next+most) {
			return false
		}
		next = e.addr() + int64(e.size)
	}
	end := c.bf.Size - eof
	return end >= next+least && end <= next+most
}

// lines returns the lines of the slice at an address.
func (x *craiCheck) lines(addr int64) []craiEntry {
	i, ok := slices.BinarySearchFunc(x.at[:len(x.at)-1], addr, func(k int32, a int64) int { return cmp.Compare(x.es[k].addr(), a) })
	if !ok {
		return nil
	}
	return x.es[x.at[i]:x.at[i+1]]
}

// look compares some slices of the index with the file. It returns false if
// the containers have several slices.
func (x *craiCheck) look(which []int) (ok bool, err error) {
	var several atomic.Bool
	err = inParallel(len(which), craiWorkers, func(k int) error {
		e := x.es[x.at[which[k]]]
		h, err := x.c.header(e.cont)
		if err != nil || len(h.marks) != 1 || h.marks[0] != e.rel || h.next != h.data+int64(e.rel)+int64(e.size) {
			several.Store(true)
			return nil
		}
		return x.slice(which[k], h, e.cramSlice)
	})
	if several.Load() {
		return false, nil
	}
	if err == nil {
		err = x.result(len(x.at) - 1)
	}
	if err != nil {
		return true, err
	}
	x.c.setSlices(cramSlicesOf(x.es))
	return true, nil
}

func (x *craiCheck) result(slices int) error {
	if x.missing == 0 {
		return nil
	}
	return fmt.Errorf("索引不完整，文件的 %d 个切片中缺少 %d 个的内容（第一处在 %s）", slices, x.missing, x.where)
}

// miss notes that slice k is not, or not fully, in the index.
func (x *craiCheck) miss(k int, tid int32, start, span int64) {
	x.mu.Lock()
	if x.missing++; x.missing == 1 || k < x.first {
		x.first, x.where = k, x.c.bf.place(tid, start, span)
	}
	x.mu.Unlock()
}

// slice compares slice k of the file with its lines.
func (x *craiCheck) slice(k int, h *cramCont, s cramSlice) error {
	i, known := slices.BinarySearchFunc(x.at[:x.n()], s.addr(), func(k int32, a int64) int { return cmp.Compare(x.es[k].addr(), a) })
	if h.tid == -1 {
		if known {
			x.note(i)
		}
		return nil
	}
	sh, err := x.c.sliceHead(h, s)
	if err != nil {
		return err
	}
	short, err := x.c.shortSpans(h, sh)
	if err != nil {
		return err
	}
	if short {
		x.short.Store(true)
	}
	switch {
	case sh.tid >= 0:
		if !known || !x.c.covers(x.craiLines, i, craiEntry{sh.tid, sh.start, sh.span, s}) {
			x.miss(k, sh.tid, sh.start, sh.span)
		} else if !short {
			x.note(i)
		}
	case sh.tid == -2:
		refs, err := x.c.sliceRefs(s)
		if err != nil {
			return err
		}
		for _, t := range refs {
			if t >= 0 && !slices.ContainsFunc(x.lines(s.addr()), func(e craiEntry) bool { return e.tid == t }) {
				x.miss(k, t, 1, x.c.bf.Refs[t].Len)
				break
			}
		}
	}
	return nil
}

// walk reads the headers of all containers and compares every slice.
func (x *craiCheck) walk() error {
	c, bf := x.c, x.c.bf
	var conts []int64
	for _, k := range x.at[:len(x.at)-1] {
		if o := x.es[k].cont; len(conts) == 0 || conts[len(conts)-1] != o {
			conts = append(conts, o)
		}
	}
	heads := make([]*cramCont, len(conts))
	foreign := inParallel(len(conts), craiWorkers, func(i int) (err error) {
		if conts[i] < c.first {
			return errForeign
		}
		heads[i], err = c.header(conts[i])
		return err
	}) != nil
	if foreign { // the file may also be damaged there: then the walk ends there
		conts = nil
	}
	type item struct {
		h *cramCont
		s cramSlice
	}
	var all []item
	known, i := 0, 0
	for off := c.first; off < bf.Size; {
		var h *cramCont
		if i < len(conts) && conts[i] <= off {
			if conts[i] < off {
				return errForeign
			}
			h = heads[i]
			i++
		} else {
			var err error
			if h, err = c.header(off); err != nil {
				return err
			}
		}
		for _, s := range h.slicesOf() {
			all = append(all, item{h, s})
			if len(x.lines(s.addr())) > 0 {
				known++
			}
		}
		off = h.next
	}
	if foreign || i < len(conts) || known < len(x.at)-1 {
		return errForeign
	}
	if err := inParallel(len(all), craiWorkers, func(k int) error { return x.slice(k, all[k].h, all[k].s) }); err != nil {
		return err
	}
	if err := x.result(len(all)); err != nil {
		return err
	}
	sl := make([]cramSlice, len(all))
	for k := range all {
		sl[k] = all[k].s
	}
	c.setSlices(sl) // as the file itself has them
	return nil
}

func cramSlicesOf(es []craiEntry) []cramSlice {
	sl := make([]cramSlice, len(es))
	for i := range es {
		sl[i] = es[i].cramSlice
	}
	return sl
}

var errForeign = errors.New("索引与文件的内容对不上，可能属于另一个文件或文件的旧版本")

// sliceRefs returns the reference sequences of the records of a slice, each
// once, in their order.
func (c *cramFile) sliceRefs(s cramSlice) (refs []int32, err error) {
	h, err := c.container(s.cont)
	if err != nil {
		return nil, err
	}
	if e := h.comp.ser[dsRI]; e == nil || e.kind != encExternal {
		es, err := c.spansOf(s)
		for _, x := range es {
			refs = append(refs, x.tid)
		}
		return refs, err
	}
	defer func() {
		if x := recover(); x != nil { // damaged data: never crash
			err = errCramData
		}
		if errors.Is(err, errCramData) {
			err = fmt.Errorf("%w（容器 @%d 的切片 @%d）", err, s.cont, s.rel)
		}
	}()
	raw := make([]byte, int64(s.size)+inSlack)[:s.size]
	if _, err := c.bf.f.ReadAt(raw, h.data+int64(s.rel)); err != nil {
		return nil, err
	}
	r, mem := &crBuf{b: raw}, new(codecMem)
	hb, err := c.block(r)
	if err != nil {
		return nil, err
	}
	hd, err := hb.data(c, mem)
	if err != nil {
		return nil, err
	}
	q := &crBuf{b: hd}
	q.itf8()
	q.itf8()
	q.itf8()
	nrec := int(q.itf8())
	if c.major >= 3 {
		q.ltf8()
	} else {
		q.itf8()
	}
	nblk := int(q.itf8())
	if q.bad || hb.kind != 2 || nblk < 1 || nblk > 10000 {
		return nil, errCramData
	}
	for i := 0; i < nblk; i++ {
		b, err := c.block(r)
		if err != nil {
			return nil, err
		}
		if b.kind != 4 || b.id != h.comp.ser[dsRI].id {
			continue
		}
		d, err := b.data(c, mem)
		if err != nil {
			return nil, err
		}
		v := &crBuf{b: d}
		for ; nrec > 0; nrec-- {
			t := v.itf8()
			if v.bad || t < -1 || int(t) >= len(c.bf.Refs) {
				return nil, errCramData
			}
			if k := len(refs); k == 0 || refs[k-1] != t {
				refs = append(refs, t)
			}
		}
		return refs, nil
	}
	return nil, errCramData
}

// --------------------------------------------------------------------- BAM

// gap is a part of the file that an index says nothing about.
type gap struct{ beg, end uint64 }

// checkBai looks for alignments that a .bai or .csi file does not list. Every
// alignment belongs to a chunk of one of its bins, so that all chunks
// together cover the file from the first alignment to the last without a gap.
// Where they do not, the file is looked at.
//
// The numbers also have to agree with each other: the file is sorted, so that
// the chunks follow each other as the bins do, and so do the places in the
// linear index. Whether they agree with the file shows when it is read, see
// proof.go.
func (bf *BamFile) checkBai(ix *Index) error {
	type span struct {
		beg, end uint64
		gaps     []gap
	}
	spans := make([]span, len(ix.Refs))
	limit := uint64(bf.Size) << 16
	err := inParallel(len(ix.Refs), runtime.GOMAXPROCS(0), func(t int) error {
		ri := &ix.Refs[t]
		s := &spans[t]
		leaf := uint32(binFirst(ix.Depth))
		first := true
		inconsistent := func() error { return fmt.Errorf("索引内部不一致（%s）", bf.Refs[t].Name) }
		var most struct { // the chunk whose first alignment begins last, as its bin has it
			c   Chunk
			num uint32
			lo  int64
		}
		lin := newLinCheck(ri.Lin)
		for c, b := range ri.inOrder(ix.Depth) {
			if c.End < c.Beg {
				return errForeign
			}
			if c.End > limit {
				return bf.beyond()
			}
			num := b.num
			lo, hi := ix.levelRange(num, b.level)
			if hi <= most.lo { // it would begin before that; the file decides
				q := &prober{bf: bf}
				if !q.belongs(ix, int32(t), c, num) || !q.belongs(ix, int32(t), most.c, most.num) {
					return inconsistent()
				}
				most.lo = lo
			}
			if lo >= most.lo {
				most.c, most.num, most.lo = c, num, lo
			}
			lin.chunk(c, lo, hi)
			if first {
				s.beg, s.end, first = c.Beg, c.End, false
			} else if c.Beg > s.end {
				s.gaps = append(s.gaps, gap{s.end, c.Beg})
			}
			s.end = max(s.end, c.End)
		}
		level, last := uint(0), uint64(0)
		for i := range ri.Bins {
			b := &ri.Bins[i]
			if ix.Kind == "CSI" {
				for level < ix.Depth && int64(b.num) >= binFirst(level+1) {
					level, last = level+1, 0
				}
				if b.loff != 0 && b.loff < last {
					return inconsistent()
				}
				last = max(last, b.loff)
			}
			if b.n == 0 {
				continue
			}
			begin := ri.Chunks[b.at].Beg
			// where a query may begin to read must not be behind the first
			// alignment of the bin
			if ix.Kind == "CSI" && b.loff > begin ||
				ix.Kind == "BAI" && b.num >= leaf && int64(b.num-leaf) < int64(len(ri.Lin)) && ri.Lin[b.num-leaf] > begin {
				return inconsistent()
			}
		}
		for _, v := range ri.Lin {
			if v != 0 && v < last {
				return inconsistent()
			}
			last = max(last, v)
		}
		if wrong, err := lin.wrong(bf, int32(t)); err != nil {
			return err
		} else if wrong {
			return inconsistent()
		}
		return nil
	})
	if err != nil {
		return err
	}
	at := bf.FirstVoff
	var gaps []gap
	for t := range spans {
		s := &spans[t]
		if s.end == 0 {
			continue
		}
		if s.beg < at && s.beg>>16 != at>>16 {
			return errForeign
		}
		if s.beg > at {
			gaps = append(gaps, gap{at, s.beg})
		}
		gaps = append(gaps, s.gaps...)
		at = max(at, s.end)
	}
	gaps = append(gaps, gap{at, ^uint64(0)})
	// Indexes differ in what they say about the end of a block, and some leave
	// out reads that are not aligned: that makes many gaps with nothing in
	// them. The largest are looked at.
	const most = 256
	if len(gaps) > most {
		slices.SortFunc(gaps, func(a, b gap) int { return cmp.Compare(b.end-b.beg, a.end-a.beg) })
		gaps = gaps[:most]
		slices.SortFunc(gaps, func(a, b gap) int { return cmp.Compare(a.beg, b.beg) })
	}
	return inParallel(len(gaps), 4, func(i int) error {
		tid, pos, n, err := bf.firstAligned(gaps[i].beg, gaps[i].end)
		if err != nil {
			return errForeign
		}
		if tid >= 0 {
			return fmt.Errorf("索引不完整，缺少 %s 起的比对", bf.place(tid, pos+1, n))
		}
		return nil
	})
}

// belongs tells whether the first alignment of a chunk is one of its bin, or
// of a smaller one inside it.
func (q *prober) belongs(ix *Index, tid int32, c Chunk, num uint32) bool {
	p, err := q.at(c.Beg)
	if err != nil || p.tid != tid {
		return false
	}
	end, err := q.end(p)
	b := reg2bin(p.pos, end, ix.MinShift, ix.Depth)
	for b != num && b > 0 {
		b = (b - 1) >> 3
	}
	return err == nil && b == num
}

// linCheck compares the linear index of a sequence with its bins. It gives
// for every window where the first alignment that overlaps it is. That one
// must be in a chunk of a bin that overlaps the window as well.
type linCheck struct {
	runs []linRun
	next int // the first one that further chunks may contain
}

// linRun is a number of windows with the same place: those without
// alignments have that of a neighbour.
type linRun struct {
	voff       uint64
	first, end int32 // windows
	in, ok     bool  // in a chunk, in one of a bin that overlaps the windows
}

func newLinCheck(lin []uint64) *linCheck {
	runs := make([]linRun, len(lin))
	n, last := 0, uint64(0)
	for w, v := range lin {
		if v == last && n > 0 {
			runs[n-1].end++
		} else if v != 0 {
			runs[n] = linRun{voff: v, first: int32(w), end: int32(w + 1)}
			n++
		}
		last = v
	}
	return &linCheck{runs: runs[:n]}
}

// chunk is called for every chunk, in order, with the range of its bin.
func (x *linCheck) chunk(c Chunk, lo, hi int64) {
	for x.next < len(x.runs) && x.runs[x.next].voff < c.Beg {
		x.next++
	}
	for i := x.next; i < len(x.runs) && x.runs[i].voff < c.End; i++ {
		r := &x.runs[i]
		r.in, r.ok = true, r.ok || lo < int64(r.end)<<14 && int64(r.first)<<14 < hi
	}
}

// wrong tells whether there is an alignment in a bin that it does not belong
// to. Not all programs may mean the same by the linear index, so the file
// decides.
func (x *linCheck) wrong(bf *BamFile, tid int32) (bool, error) {
	q := &prober{bf: bf}
	looks := 0
	for i := range x.runs {
		r := &x.runs[i]
		if !r.in || r.ok {
			continue
		}
		if looks++; looks > 64 {
			break
		}
		p, err := q.at(r.voff)
		if err != nil {
			return false, err
		}
		if !p.aligned() || p.tid != tid || p.pos >= int64(r.end)<<14 {
			continue
		}
		if end, err := q.end(p); err != nil {
			return false, err
		} else if end > int64(r.first)<<14 {
			return true, nil
		}
	}
	return false, nil
}

// binAt is a bin and its level.
type binAt struct {
	num   uint32
	level uint
}

// inOrder returns the chunks of all bins, with the numbers of these, in the
// order of the file. The bins of a level follow each other in the file, so
// that the levels only have to be merged; an index that is not like that is
// sorted.
func (ri *RefIndex) inOrder(depth uint) iter.Seq2[Chunk, binAt] {
	type level struct {
		binAt
		bins   []indexBin
		chunks []Chunk
	}
	return func(yield func(Chunk, binAt) bool) {
		var ls []level
		sorted := true
		for l := uint(0); l <= depth; l++ {
			bins := ri.Bins[ri.from(uint32(binFirst(l))):ri.from(uint32(binFirst(l+1)))]
			last := uint64(0)
			for i := range bins {
				for _, c := range ri.chunks(&bins[i]) {
					sorted = sorted && c.Beg >= last
					last = c.Beg
				}
			}
			if len(bins) > 0 {
				ls = append(ls, level{binAt{bins[0].num, l}, bins[1:], ri.chunks(&bins[0])})
			}
		}
		if !sorted {
			type item struct {
				c Chunk
				b binAt
			}
			var all []item
			l := uint(0)
			for i := range ri.Bins {
				for l < depth && int64(ri.Bins[i].num) >= binFirst(l+1) {
					l++
				}
				for _, c := range ri.chunks(&ri.Bins[i]) {
					all = append(all, item{c, binAt{ri.Bins[i].num, l}})
				}
			}
			slices.SortStableFunc(all, func(a, b item) int { return cmp.Compare(a.c.Beg, b.c.Beg) })
			for _, x := range all {
				if !yield(x.c, x.b) {
					return
				}
			}
			return
		}
		for {
			var next *level
			for i := range ls {
				l := &ls[i]
				for len(l.chunks) == 0 && len(l.bins) > 0 {
					l.num, l.chunks, l.bins = l.bins[0].num, ri.chunks(&l.bins[0]), l.bins[1:]
				}
				if len(l.chunks) > 0 && (next == nil || l.chunks[0].Beg < next.chunks[0].Beg) {
					next = l
				}
			}
			if next == nil || !yield(next.chunks[0], next.binAt) {
				return
			}
			next.chunks = next.chunks[1:]
		}
	}
}

// beyond is the error for an index that points behind the end of the file.
func (bf *BamFile) beyond() error {
	if !bf.hasEOF() {
		return errCutShort
	}
	return errForeign
}

// firstAligned returns the first alignment that begins between two virtual
// offsets (tid -1: there is none). The rest of the file after the last
// sequence holds reads without a place, the first of which ends the search.
func (bf *BamFile) firstAligned(beg, end uint64) (tid int32, pos, n int64, err error) {
	tid = -1
	if beg>>16 >= uint64(bf.Size) {
		return
	}
	rr := newRecordReader(bf.f, bf.Size)
	rr.near = max(int64(beg>>16), 1) // a few blocks are enough
	var bad error
	err = rr.scan(beg, end, func(rec []byte, voff uint64) bool {
		if voff >= end {
			return false
		}
		t := int32(le32(rec))
		if t < 0 {
			return false
		}
		if int(t) >= len(bf.Refs) {
			bad = errCorrupt
			return false
		}
		if le16(rec[14:])&fUnmapped != 0 {
			return true
		}
		p := int64(int32(le32(rec[4:])))
		tid, pos, n = t, p, max(recordEnd(rec, p)-p, 1)
		return false
	})
	if err == nil {
		err = bad
	}
	return
}

// fits tells why an index cannot be used for the file.
func (bf *BamFile) fits(ix *Index) error {
	if len(ix.Refs) != len(bf.Refs) {
		return errors.New("索引与 " + bf.format() + " 的参考序列数量不一致，可能不是这个文件的索引")
	}
	var longest int64
	for _, r := range bf.Refs {
		longest = max(longest, r.Len)
	}
	if bf.cram != nil {
		return bf.cram.checkCrai(ix)
	}
	if ix.Kind == "BAI" && longest > 1<<29 {
		return errors.New("索引是 BAI 格式，不能用于长度超过 512 Mb 的染色体，需要 CSI 索引")
	}
	if longest > int64(1)<<(ix.MinShift+3*ix.Depth) {
		return errors.New("索引的坐标范围比最长的染色体短")
	}
	return bf.checkBai(ix)
}
