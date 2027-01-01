package main

import (
	"context"
	"encoding/binary"
	"errors"
	"math"
	"slices"
	"sort"
	"sync"
	"sync/atomic"
	"time"
	"unsafe"
)

// Filter mirrors samtools depth / PanDepth semantics: reads with any of the
// Excl flag bits are skipped (default 1796 = UNMAP|SECONDARY|QCFAIL|DUP),
// reads must have all Incl bits, MAPQ >= MinMapQ. Only M/=/X bases count
// (plus D when CountDel, like samtools depth -J); N (splice) never counts.
// NoOverlap counts the overlap of a read pair only once: the mate that comes
// first in the file keeps the bases it counts. With OverlapFirst the later
// mate counts nothing before the end of the earlier one, also where that has
// a deletion or a low-quality base: this is what samtools depth -s does.
// Unique, Primary, MinIdent and MinLen are alignment-quality filters (qual.go).
type Filter struct {
	MinMapQ   int     `json:"mapq"`
	Excl      uint16  `json:"excl"`
	Incl      uint16  `json:"incl"`
	CountDel  bool    `json:"countDel"`
	NoOverlap bool    `json:"noOverlap"`
	Unique    bool    `json:"unique"`   // uniquely mapped reads only
	Primary   bool    `json:"primary"`  // best (primary) alignment of each read only
	MinIdent  float64 `json:"minIdent"` // minimum gap-compressed identity, 0..1
	MinLen    int     `json:"minLen"`   // minimum aligned read bases
	// Undeterminable attributes (counted either way, see Segment.MapQ255 and
	// Segment.NoIdent): MAPQ 255 means "not available" (SAM spec). While a
	// MAPQ threshold is active (-q > 0 or Unique) such reads are kept unless
	// MapQ255Drop; reads without a known identity are kept unless NoIdentDrop.
	MapQ255Drop bool `json:"mapq255Drop,omitempty"`
	NoIdentDrop bool `json:"noIdentDrop,omitempty"`
	// Base quality: M/=/X bases count only when their quality is at least
	// MinBaseQ (deletions have no base and are not affected). Reads stored
	// without qualities (QUAL "*") are undeterminable while MinBaseQ is set:
	// kept with every base counted, or dropped with NoQualDrop; NoSeqDrop
	// drops those that have no sequence either, as samtools depth -q does.
	MinBaseQ   int  `json:"minBaseQ,omitempty"`
	NoQualDrop bool `json:"noQualDrop,omitempty"`
	NoSeqDrop  bool `json:"noSeqDrop,omitempty"`

	OverlapFirst bool `json:"overlapFirst,omitempty"` // only with NoOverlap
}

// dropsNoQual tells whether a record without base qualities is dropped.
func (f *Filter) dropsNoQual(rec []byte) bool {
	return f.NoQualDrop || f.NoSeqDrop && le32(rec[16:]) == 0
}

// forMate returns the positions that the mate of an alignment from pos to end
// must not count again: those that the alignment counts (bl), or all.
func (f *Filter) forMate(bl []span, pos, end int64) []span {
	if f.OverlapFirst {
		return []span{{pos, end}}
	}
	return append([]span(nil), bl...)
}

func DefaultFilter() Filter { return Filter{Excl: 1796} }

var errNoIndex = errors.New("该文件没有索引 (.bai/.csi/.crai)，请先建立索引")

// Progress counts processed compressed bytes.
type Progress struct {
	total atomic.Int64
	done  atomic.Int64
}

func (p *Progress) setTotal(n int64) { p.total.Store(n) }
func (p *Progress) addTotal(n int64) { p.total.Add(n) }
func (p *Progress) add(n int64)      { p.done.Add(n) }
func (p *Progress) Fraction() float64 {
	t := p.total.Load()
	if t <= 0 {
		return 0
	}
	return math.Min(1, float64(p.done.Load())/float64(t))
}

// Depth histograms are dense below histCap; depths >= histCap are counted
// exactly in a sparse table (Segment.HistHi), so quantiles stay exact at any
// depth.
const histCap = 1<<16 - 1

// unitAcc accumulates one output point: a bin, or a display bucket of K bins.
type unitAcc struct {
	sum  uint64
	len  uint32
	cov  uint32
	minD uint32  // per-base minimum
	maxD uint32  // per-base maximum
	minM float32 // minimum of bin means (K > 1)
	maxM float32 // maximum of bin means
}

func newUnit() unitAcc { return unitAcc{minD: math.MaxUint32, minM: math.MaxFloat32, maxM: -1} }

func (u *unitAcc) merge(o *unitAcc) {
	u.sum += o.sum
	u.len += o.len
	u.cov += o.cov
	u.minD = min(u.minD, o.minD)
	u.maxD = max(u.maxD, o.maxD)
	u.minM = min(u.minM, o.minM)
	u.maxM = max(u.maxM, o.maxM)
}

// Segment is one contiguous region [Start, End) of reference Tid, reduced
// to bins of Bin bp, grouped K bins per output unit.
type Segment struct {
	Tid        int
	Start, End int64
	Bin        int64
	K          int64
	Unit       int64
	FirstUnit  int64
	Units      []unitAcc
	Hist       []uint64          // positions by depth, as far as there are any
	HistHi     map[uint32]uint64 // depths >= histCap
	MaxDepth   uint32
	Reads      uint64
	NoIdent    uint64 // reads whose identity is unknown while MinIdent is set
	NoQual     uint64 // reads without base qualities while MinBaseQ is set
	MapQ255    uint64 // reads with MAPQ 255 (unavailable) while a MAPQ threshold is set
	hist       bool   // Hist is wanted
	spanning   bool   // bins larger than a task: partial bins are merged
	mu         sync.Mutex
}

// NewSegment prepares a segment; maxPoints > 0 groups bins into at most
// about maxPoints display units (each unit = K whole bins).
func NewSegment(tid int, start, end, bin int64, maxPoints int, hist bool) *Segment {
	if bin < 1 {
		bin = 1
	}
	s := &Segment{Tid: tid, Start: start, End: end, Bin: bin, K: 1, hist: hist}
	nb := (end-1)/bin - start/bin + 1
	if maxPoints > 0 && nb > int64(maxPoints) && bin <= maxAlignedBin {
		s.K = (nb + int64(maxPoints) - 1) / int64(maxPoints)
	}
	s.Unit = s.K * bin
	s.FirstUnit = start / s.Unit
	n := (end-1)/s.Unit - s.FirstUnit + 1
	s.Units = make([]unitAcc, n)
	for i := range s.Units {
		s.Units[i] = newUnit()
	}
	return s
}

// UnitRange returns the genomic interval of output unit i.
func (s *Segment) UnitRange(i int) (int64, int64) {
	a := (s.FirstUnit + int64(i)) * s.Unit
	return max(a, s.Start), min(a+s.Unit, s.End)
}

const maxAlignedBin = 8 << 20 // bins up to this size never cross task boundaries

// taskLimits are the least and the greatest length of tasks.
type taskLimits struct{ least, most int64 }

const shortTask = 32 << 10

// limitsFor returns the length below which reads that reach over the border
// of a task, and are read twice, cost too much, or for CRAM the slices that
// do, and the length up to which longer tasks save time: beyond that they
// only take memory.
func limitsFor(files ...*BamFile) taskLimits {
	l := taskLimits{shortTask, 0}
	for _, f := range files {
		l.least = max(l.least, min(16*int64(f.SpanP99), 4<<20), min(4*f.index().sliceSpan(), 1<<20))
	}
	l.most = min(max(2*l.least, 512<<10), 2<<20)
	return l
}

// sliceSpan returns the usual length of what a slice of a CRAM file covers.
func (ix *Index) sliceSpan() int64 {
	if ix == nil || len(ix.crai) == 0 {
		return 0
	}
	var spans []int64
	for step, i := len(ix.crai)/100+1, 0; i < len(ix.crai); i += step {
		if e := &ix.crai[i]; e.tid >= 0 {
			spans = append(spans, e.span)
		}
	}
	if len(spans) == 0 {
		return 0
	}
	slices.Sort(spans)
	return spans[len(spans)/2]
}

// taskSize returns the length of the tasks for totalLen positions.
func taskSize(totalLen, bin int64, threads int, l taskLimits) int64 {
	t := totalLen / int64(threads*4)
	t = max(t, l.least)
	if totalLen < t*int64(threads) && l.least > shortTask { // better that than idle threads
		t = max(totalLen/int64(threads), l.least/8, shortTask)
	}
	t = min(t, l.most)
	if bin <= maxAlignedBin {
		t = (t + bin - 1) / bin * bin
	}
	return t
}

// cutter divides regions into tasks. The last ones are shorter: where the
// cores of a processor differ in speed, as on Apple silicon, a slow one would
// else still be busy with a long task when the others have nothing left.
type cutter struct {
	t, unit int64 // length of tasks; what it and their ends are multiples of
	least   int64 // of the short ones
	left    int64 // positions still to come
	threads int64
}

func newCutter(t, unit, totalLen int64, threads int, l taskLimits) *cutter {
	if unit > maxAlignedBin {
		unit = 1
	}
	return &cutter{t: t, unit: max(unit, 1), least: max(l.least, 2*shortTask, t/4), left: totalLen, threads: int64(threads)}
}

// next returns the end of the task that begins at ts in a region up to end.
func (c *cutter) next(ts, end int64) int64 {
	t := c.t
	for c.threads > 1 && c.left < c.threads*t && t/2 >= c.least {
		h := (t/2 + c.unit - 1) / c.unit * c.unit
		if h >= t {
			break
		}
		t = h
	}
	te := min((ts+t)/c.unit*c.unit, end)
	c.left -= te - ts
	return te
}

type task struct {
	file   *BamFile
	seg    *Segment
	ts, te int64
	chunks []Chunk
	cbytes int64
	share  []cacheRange
	near   int64 // file offset of the first alignment that reaches te, if known
	tiles  []*tile
	proof  *proof
	bulk   bool // see recordReader.bulk
	// reads are counted once, in the task that holds the first target base
	// they reach: exact is the sorted, disjoint union of the requested
	// regions, prior the earlier regions that overlap this one (nil exact:
	// whole references, where the start of the read decides)
	exact, prior []Region
}

// owns reports whether this task counts a read that spans [pos, end) from
// its start to its last counted base.
func (t *task) owns(pos, end int64) bool {
	if t.exact == nil {
		return pos >= t.ts || t.ts == t.seg.Start
	}
	k := firstRegion(t.exact, pos)
	if k == len(t.exact) || t.exact[k].Start >= end {
		return false // only in a gap between regions
	}
	x := max(pos, t.exact[k].Start)
	if x < t.ts || x >= t.te {
		return false
	}
	for _, r := range t.prior {
		if r.Start <= x && x < r.End {
			return false
		}
	}
	return true
}

// chunkSpan returns the first and last compressed offsets of chunks.
func chunkSpan(ch []Chunk) (lo, hi int64, ok bool) {
	if len(ch) == 0 {
		return 0, 0, false
	}
	lo, hi = int64(ch[0].Beg>>16), int64(ch[0].End>>16)
	for _, c := range ch {
		lo = min(lo, int64(c.Beg>>16))
		hi = max(hi, int64(c.End>>16))
	}
	return lo, hi, true
}

// shareRange is the part of the file that both a task and the next task on
// the same reference decompress: from where the next task's chunks begin to
// where this task's chunks end.
func shareRange(cur, next []Chunk) (cacheRange, bool) {
	_, hi, ok1 := chunkSpan(cur)
	lo, _, ok2 := chunkSpan(next)
	if !ok1 || !ok2 || lo > hi {
		return cacheRange{}, false
	}
	return cacheRange{lo: lo, hi: hi + 1}, true
}

// shareWith notes for two neighbouring tasks what both decompress; ca and cb
// are their chunks.
func shareWith(a, b *[]cacheRange, ca, cb []Chunk) {
	if r, ok := shareRange(ca, cb); ok {
		*b = append(*b, r)
		r.after = true
		*a = append(*a, r)
	}
}

type span struct{ s, e int64 }

// mateRec is the first-seen read of a pair whose mate starts inside it.
// The mate must be the other read end, start at mpos and point back to pos.
type mateRec struct {
	blocks  []span
	set     []uint64 // instead of blocks: the positions, relative to pos (posbits.go)
	pos     int64
	mpos    int64
	readEnd uint16 // fRead1 or fRead2
	voff    uint64 // BGZF virtual offset (compare evidence)
}

func (m *mateRec) spans() []span {
	if m.set != nil {
		return bitSpans(nil, m.set, m.pos)
	}
	return m.blocks
}

// removeFrom removes from the set w of positions relative to pos, not before
// m.pos, those that m has too.
func (m *mateRec) removeFrom(w []uint64, pos int64) {
	if m.set != nil {
		d := int(pos - m.pos)
		for i := range w {
			w[i] &^= bitsAt(m.set, d+i<<6)
		}
		return
	}
	for _, b := range m.blocks {
		clearBits(w, int(max(b.s-pos, 0)), int(min(b.e-pos, int64(len(w))<<6)))
	}
}

// mateStarts tells where mates of pending records start: the low bits of
// their positions. Most records need no look at the pending ones.
type mateStarts [1 << 10]uint64

func (m *mateStarts) add(pos int64)      { m[pos>>6&1023] |= 1 << (pos & 63) }
func (m *mateStarts) has(pos int64) bool { return m[pos>>6&1023]>>(pos&63)&1 != 0 }

type worker struct {
	rr      *recordReader
	diff    []int32
	hist    *[4][histCap + 1]uint32
	units   []unitAcc
	pending map[string]mateRec
	mates   map[uint64]mateRec // the same, from tiles
	makers  []*tileMaker
	blocks  []span
	starts  mateStarts
	low     posCounts // with a minimum base quality: depth from records taken as sets of positions
	qset    []uint64  // bases of sufficient quality
	rset    []uint64  // positions counted
	reads   uint64
	noIdent uint64
	noQual  uint64
	mapq255 uint64
	hi      map[uint32]uint64 // histogram counts for depths >= histCap
	prof    profCounters
	fillNs  int64    // profile: time in fill during the current task
	lim     []int64  // export: chromosome length per file
	sb      slideBuf // export: sliding windows
	cells   []fwin   // the stretches they are made of
	cellGC  [][2]uint32
	depths  [][]int32 // export: per-file depth
	seq     []byte
	site    []byte
	zip     *siteZip // export: per-base text, compressed
	wins    []winRec // export: windows of a task
	file    *BamFile
}

var workerPool = sync.Pool{New: func() any { return &worker{} }}

func getWorker(bf *BamFile) *worker {
	w := workerPool.Get().(*worker)
	w.attach(bf)
	return w
}

// attach points the worker's reader at another BAM file.
func (w *worker) attach(bf *BamFile) {
	if w.rr == nil {
		w.rr = newRecordReader(bf.f, bf.Size)
	} else if w.file != bf {
		w.rr.br.source(bf.f)
		w.rr.br.size = bf.Size
		w.rr.br.bufN, w.rr.br.bufOff = 0, 0
	}
	w.rr.file = bf
	w.rr.need = cnAll
	w.rr.track = true
	w.file = bf
}

// flushProf moves the worker's and its reader's counters into the profile.
func (w *worker) flushProf() {
	if !prof.on {
		return
	}
	prof.tasks.Add(1)
	if rr := w.rr; rr != nil {
		prof.blocks.Add(rr.blocks)
		prof.cacheHit.Add(rr.hits)
		prof.comp.Add(rr.comp)
		prof.uncomp.Add(rr.uncomp)
		prof.tInflate.Add(rr.tInflate)
		prof.physical.Add(rr.br.phys)
		prof.tRead.Add(rr.br.tRead)
		rr.blocks, rr.hits, rr.comp, rr.uncomp, rr.tInflate, rr.br.phys, rr.br.tRead = 0, 0, 0, 0, 0, 0, 0
	}
	prof.addWorker(w)
}

// timeFill runs fill and books its time, minus reading and decompressing,
// as record parsing.
func (w *worker) timeFill(t *task, flt *Filter) error {
	if !prof.on {
		return w.fill(t, flt)
	}
	t0 := time.Now()
	r0, i0 := w.rr.br.tRead, w.rr.tInflate
	err := w.fill(t, flt)
	d := int64(time.Since(t0))
	w.fillNs += d
	prof.tParse.Add(d - (w.rr.br.tRead - r0) - (w.rr.tInflate - i0))
	return err
}

func putWorker(w *worker) {
	if cap(w.diff) > 16<<20 { // do not keep huge buffers around
		w.diff = nil
	}
	if w.rr != nil && len(w.rr.mem) > 64<<20 {
		w.rr.mem = nil
	}
	w.depths, w.site = nil, nil
	workerPool.Put(w)
}

func chunkBytes(ch []Chunk) int64 {
	var n int64
	for _, c := range ch {
		n += int64(c.End>>16) - int64(c.Beg>>16) + 32<<10
	}
	return n
}

// makeTasks splits segments into index-backed tasks.
func (bf *BamFile) makeTasks(segs []*Segment, threads int, maxT int64) ([]*task, error) {
	ix := bf.index()
	if ix == nil {
		return nil, errNoIndex
	}
	lens := limitsFor(bf)
	var total int64
	for _, s := range segs {
		total += s.End - s.Start
	}
	var tasks []*task
	left := total
	for _, s := range segs {
		T := taskSize(total, s.Bin, threads, lens)
		if maxT > 0 && T > maxT {
			T = max(maxT/s.Bin, 1) * s.Bin
			if s.Bin > maxAlignedBin {
				T = maxT
			}
		}
		s.spanning = s.Bin > T
		cut := newCutter(T, s.Bin, left, threads, lens)
		first := len(tasks)
		for ts := s.Start; ts < s.End; {
			te := cut.next(ts, s.End)
			ch := ix.Query(s.Tid, ts, te)
			tasks = append(tasks, &task{file: bf, seg: s, ts: ts, te: te, chunks: ch, cbytes: chunkBytes(ch), near: ix.nearEnd(s.Tid, te)})
			ts = te
		}
		left -= s.End - s.Start
		for i := first + 1; i < len(tasks); i++ {
			shareWith(&tasks[i-1].share, &tasks[i].share, tasks[i-1].chunks, tasks[i].chunks)
		}
	}
	bf.proveTasks(tasks)
	return tasks, nil
}

// fill decodes all reads overlapping the task window into the diff array.
func (w *worker) fill(t *task, flt *Filter) error {
	if tiles != nil && w.file != nil && flt.MinBaseQ <= 0 { // the viewer has seen this region
		if tl := tiles.find(w.file.ID, t.seg.Tid, t.ts, t.te, flt.tileParts()); tl != nil {
			if t.proof != nil {
				t.proof.other = true
			}
			w.fillTiles(t, flt, tl)
			return nil
		}
	}
	if t.proof == nil {
		t.proof = &proof{bf: w.file, chunks: t.chunks, trust: true}
	}
	n := int(t.te - t.ts)
	if cap(w.diff) < n+1 {
		w.diff = make([]int32, n+1)
	}
	diff := w.diff[:n+1]
	clear(diff)
	w.reads, w.noIdent, w.mapq255, w.noQual = 0, 0, 0, 0
	if len(t.chunks) == 0 {
		return w.none(t.proof)
	}
	tid := int32(t.seg.Tid)
	ts, te := t.ts, t.te
	lim := t.proof.limit()
	excl, incl, minQ := flt.flagsAndMapQ()
	needQ := flt.needQual()
	countDel, noOv, ovFirst, minBQ := flt.CountDel, flt.NoOverlap, flt.OverlapFirst, flt.MinBaseQ
	q255 := minQ > 0 // MAPQ 255 is "unavailable" only while a threshold applies
	rgKey := noOv && w.file != nil && w.file.MultiRG
	if noOv {
		if w.pending == nil {
			w.pending = make(map[string]mateRec)
		} else {
			clear(w.pending)
		}
		clear(w.starts[:])
	}
	stop := false
	var key []byte
	// With a minimum base quality, an alignment is a set of positions.
	w.low.on = false
	defer func() { w.low.foldInto(diff, n, 1) }()
	quality := func(rec, cig, qual []byte, pos int64, ref int, flag uint16, voff uint64, unknown, mq255 bool) {
		w.qset = wordsFor(w.qset, len(qual))
		qualBits(w.qset, qual, minBQ, 256)
		w.rset = alignBits(w.rset, cig, ref, w.qset, len(qual), countDel)
		end := int64(endOfBits(w.rset))
		none := end == 0 || pos+end <= ts
		if none && !(ovFirst && pos+int64(ref) > ts) { // with ovFirst the mate still has to know of it
			return
		}
		if pos-ts+int64(ref) > lim {
			t.proof.reaches(voff)
		}
		dropU, drop255 := unknown && flt.NoIdentDrop, mq255 && flt.MapQ255Drop
		if none {
		} else if t.owns(pos, pos+end) { // see below
			if unknown && !drop255 {
				w.noIdent++
			}
			if mq255 && !dropU {
				w.mapq255++
			}
			if !dropU && !drop255 {
				w.reads++
			}
		} else {
			w.prof.reparsed++
		}
		if dropU || drop255 {
			return
		}
		if noOv && flag&fPaired != 0 && flag&(fSecondary|fSupp) == 0 {
			mpos := int64(int32(le32(rec[24:])))
			first := flag&fMateUnmap == 0 && int32(le32(rec[20:])) == tid && mpos >= pos && mpos < pos+int64(ref)
			if first || w.starts.has(pos) {
				key = mateKey(key[:0], rec, rgKey)
				end := flag & (fRead1 | fRead2)
				if mr, ok := w.pending[string(key)]; ok && mr.readEnd != end && mr.mpos == pos && mr.pos == mpos {
					mr.removeFrom(w.rset, pos)
					delete(w.pending, string(key))
				} else if first {
					mr := mateRec{pos: pos, mpos: mpos, readEnd: end}
					if ovFirst {
						mr.blocks = []span{{pos, pos + int64(ref)}}
					} else {
						mr.set = append([]uint64(nil), w.rset...)
					}
					w.pending[string(key)] = mr
					w.starts.add(mpos)
				}
			}
		}
		if a, b := max(ts-pos, 0), min(int64(ref), te-pos); a < b {
			addBits(w.low.get(n)[pos+a-ts:], w.rset, int(a), int(b))
		}
	}
	cb := func(rec []byte, voff uint64) bool {
		w.prof.records++
		rt := int32(le32(rec))
		if rt != tid {
			if rt > tid || rt < 0 {
				stop = true
				return false
			}
			return true
		}
		pos := int64(int32(le32(rec[4:])))
		if pos >= te {
			stop = true
			return false
		}
		flag := le16(rec[14:])
		if flag&excl != 0 || flag&incl != incl || int(rec[9]) < minQ {
			return true
		}
		mq255 := q255 && rec[9] == 255
		cig, ok := recordCigar(rec)
		if !ok {
			return true
		}
		unknown := false
		if needQ {
			if ok, unknown = qualPass(rec, cig, flt); !ok && !unknown {
				return true
			}
		}
		var qual []byte
		noQual := false
		if minBQ > 0 {
			qual = recQual(rec)
			noQual = qual == nil
		}
		if qual != nil {
			if c, ok := setCigar(cig); ok {
				quality(rec, cig, qual, pos, c.ref, flag, voff, unknown, mq255)
				return true
			}
		}
		var x int64
		w.blocks, x = appendBlocks(w.blocks[:0], pos, cig, countDel, qual, minBQ)
		bl := w.blocks
		none := spanEnd(bl) <= ts || len(bl) == 0
		if none && !(ovFirst && x > ts) {
			return true
		}
		if x-ts > lim {
			t.proof.reaches(voff)
		}
		counted := !none && t.owns(pos, spanEnd(bl))
		// Undeterminable attributes (identity, MAPQ 255, base qualities) are
		// counted whenever every other condition passes, kept or dropped.
		dropU, drop255, dropQ := unknown && flt.NoIdentDrop, mq255 && flt.MapQ255Drop, noQual && flt.dropsNoQual(rec)
		if dropU || drop255 || dropQ {
			if counted {
				if unknown && !drop255 && !dropQ {
					w.noIdent++
				}
				if mq255 && !dropU && !dropQ {
					w.mapq255++
				}
				if noQual && !dropU && !drop255 {
					w.noQual++
				}
			}
			return true
		}
		if counted {
			w.reads++
			if unknown {
				w.noIdent++
			}
			if mq255 {
				w.mapq255++
			}
			if noQual {
				w.noQual++
			}
		} else if !none {
			w.prof.reparsed++ // also seen by the task holding its start
		}
		for _, b := range bl {
			s, e := max(b.s, ts), min(b.e, te)
			if s < e {
				diff[s-ts]++
				diff[e-ts]--
			}
		}
		if noOv && flag&fPaired != 0 && flag&(fSecondary|fSupp) == 0 {
			mpos := int64(int32(le32(rec[24:])))
			first := flag&fMateUnmap == 0 && int32(le32(rec[20:])) == rt && mpos >= pos && mpos < x
			if !first && !w.starts.has(pos) {
				return true
			}
			key = mateKey(key[:0], rec, rgKey)
			end := flag & (fRead1 | fRead2)
			if mr, ok := w.pending[string(key)]; ok && mr.readEnd != end && mr.mpos == pos && mr.pos == mpos {
				for _, a := range mr.spans() {
					for _, b := range bl {
						s, e := max(a.s, b.s, ts), min(a.e, b.e, te)
						if s < e {
							diff[s-ts]--
							diff[e-ts]++
						}
					}
				}
				delete(w.pending, string(key))
			} else if first {
				w.pending[string(key)] = mateRec{blocks: flt.forMate(bl, pos, x), pos: pos, mpos: mpos, readEnd: end}
				w.starts.add(mpos)
			}
		}
		return true
	}
	w.rr.share = t.share
	w.rr.near, w.rr.bulk, w.rr.need = t.near, t.bulk, flt.cramNeed()
	defer func() { w.rr.near, w.rr.bulk, w.rr.need = 0, false, cnAll }()
	if minBQ > 0 || needQ || noOv {
		return w.rr.read(t.proof, &stop, func(beg, end uint64) error { return w.rr.scan(beg, end, cb) })
	}

	// The same without base qualities, tags and mate overlaps: blocks go
	// straight to the difference array.
	var ops cigarOps
	ops.init(countDel)
	first := ts // reads that start here or later count in this task
	switch {
	case t.exact != nil:
		first = math.MaxInt64 // t.owns tells
	case ts == t.seg.Start:
		first = math.MinInt64
	}
	parse := func(mem []byte, p, end, last int) (int, bool, error) {
		reads, reparsed, records := w.reads, w.prof.reparsed, w.prof.records
		defer func() { w.reads, w.prof.reparsed, w.prof.records = reads, reparsed, records }()
		for p < last {
			if p+36 > end {
				_, err := recordAt(mem, p, end)
				return p, true, err
			}
			h := (*[36]byte)(mem[p : p+36]) // length prefix and fixed fields
			bs := int(int32(binary.LittleEndian.Uint32(h[0:])))
			q := p + 4 + bs
			if bs < 32 || bs > 1<<30 || q > end {
				_, err := recordAt(mem, p, end)
				return p, true, err
			}
			records++
			if rt := int32(binary.LittleEndian.Uint32(h[4:])); rt != tid {
				if rt > tid || rt < 0 {
					stop = true
					return p, false, nil
				}
				p = q
				continue
			}
			pos := int64(int32(binary.LittleEndian.Uint32(h[8:])))
			if pos >= te {
				stop = true
				return p, false, nil
			}
			lname, mq, ncig := int(h[12]), int(h[13]), int(binary.LittleEndian.Uint16(h[16:]))
			flag := binary.LittleEndian.Uint16(h[18:])
			lseq := int32(binary.LittleEndian.Uint32(h[20:]))
			if flag&excl != 0 || flag&incl != incl || mq < minQ {
				p = q
				continue
			}
			co := p + 36 + lname
			ce := co + 4*ncig
			if ce > q || lseq < 0 {
				p = q
				continue
			}
			if mq == 255 && q255 || ncig == 2 {
				// the generic code: MAPQ 255 counters, CIGAR in the CG tag
				w.reads, w.prof.reparsed = reads, reparsed
				cb(mem[p+4:q:q], w.rr.voffset(p))
				reads, reparsed = w.reads, w.prof.reparsed
				p = q
				continue
			}
			if e := ops.add(diff, pos-ts, mem[co:ce:ce]); e > 0 {
				if pos >= first || t.exact != nil && t.owns(pos, ts+e) {
					reads++
				} else {
					reparsed++ // also seen by the task holding its start
				}
				if e > lim {
					t.proof.reaches(w.rr.voffset(p))
				}
			}
			p = q
		}
		return p, false, nil
	}
	return w.rr.read(t.proof, &stop, func(beg, end uint64) error { return w.rr.batches(beg, end, parse) })
}

// cigarOps adds alignments to a difference array. A CIGAR operation either
// moves along the reference with the depth counted (M, =, X, and D if asked
// for), moves without it (N, D), or does not move (I, S, H, P).
type cigarOps struct {
	adv [16]int64 // all ones: moves along the reference
	gap [16]int32 // 1: moves without counting
}

func (c *cigarOps) init(countDel bool) {
	for _, t := range [...]int{cMatch, cEqual, cDiff, cDel, cRefSkip} {
		c.adv[t] = -1
	}
	c.gap[cRefSkip] = 1
	if !countDel {
		c.gap[cDel] = 1
	}
}

// add counts the bases of the alignment at x with CIGAR cig in diff, which
// covers positions 0 to len(diff)-2; what lies outside is clipped (its
// changes cancel out at the border). It returns the end of the last counted
// block, or a negative value without any. Not inlined: inside a larger loop
// the compiler keeps the variables of this one on the stack, which costs 3%
// on long reads.
//
//go:noinline
func (c *cigarOps) add(diff []int32, x int64, cig []byte) int64 {
	n := int64(len(diff) - 1)
	at := func(x int64) int64 { return min(max(x, 0), n) }
	if len(cig) == 4 { // 150M
		v := binary.LittleEndian.Uint32(cig)
		if t := v & 15; c.adv[t] != 0 && c.gap[t] == 0 && v > 15 {
			diff[at(x)]++
			x += int64(v >> 4)
			diff[at(x)]--
			return x
		}
		return -1
	}
	// one update per operation: the end of the gap before it (at first the
	// start of the alignment) and the beginning of its own
	open := int32(1)
	i, end := 0, len(cig)&^3
	ops := unsafe.Pointer(unsafe.SliceData(cig))
	for ; i < end; i += 4 {
		v := binary.LittleEndian.Uint32((*[4]byte)(unsafe.Add(ops, i))[:])
		t := v & 15
		g := c.gap[t]
		if uint64(x) < uint64(len(diff)) {
			diff[x] += open - g
		} else {
			diff[at(x)] += open - g
		}
		open = g
		x += int64(v>>4) & c.adv[t]
	}
	diff[at(x)] += open - 1
	// the end of the last block: go back over what does not count
	for i -= 4; i >= 0; i -= 4 {
		v := binary.LittleEndian.Uint32(cig[i:])
		t := v & 15
		if c.adv[t] == 0 || v < 16 { // or of no length
			continue
		}
		if c.gap[t] == 0 {
			return x
		}
		x -= int64(v >> 4)
	}
	return -1
}

// mateKey is the key that pairs the two reads of a template: the read name,
// prefixed by the read group when the file has several (names need only be
// unique within a read group).
func mateKey(dst, rec []byte, withRG bool) []byte {
	if withRG {
		if rg, ok := auxString(auxData(rec), 'R', 'G'); ok {
			dst = append(dst, rg...)
		}
		dst = append(dst, 0)
	}
	return append(dst, rec[32:32+int(rec[8])-1]...)
}

// reduce folds the depths d of the positions of a task into its segment's
// units.
// reduce adds the depths d of a task to its segment. d is nil when the index
// has no alignments there: depth 0 everywhere, without writing and reading
// arrays of zeros (most of the genome in a targeted or small data set).
func (w *worker) reduce(t *task, d []int32) {
	seg := t.seg
	B, U := seg.Bin, seg.Unit
	ts, te := t.ts, t.te
	if d != nil {
		d = d[:te-ts]
	}
	u0 := ts/U - seg.FirstUnit
	nu := int((te-1)/U - seg.FirstUnit - u0 + 1)
	if cap(w.units) < nu {
		w.units = make([]unitAcc, nu)
	}
	units := w.units[:nu]
	for i := range units {
		units[i] = newUnit()
	}
	var maxD uint32
	for x := ts; x < te; {
		be := min((x/B+1)*B, te)
		ln := uint32(be - x)
		st := depthStat{zeros: ln}
		if d != nil {
			st = depStat(d[x-ts : be-ts])
		}
		u := &units[x/U-seg.FirstUnit-u0]
		u.sum += st.sum
		u.len += ln
		u.cov += ln - st.zeros
		u.minD = min(u.minD, st.mn)
		u.maxD = max(u.maxD, st.mx)
		if !seg.spanning {
			m := float32(float64(st.sum) / float64(ln))
			u.minM = min(u.minM, m)
			u.maxM = max(u.maxM, m)
		}
		maxD = max(maxD, st.mx)
		x = be
	}
	if seg.hist && d != nil {
		w.countDepths(d, maxD)
	}
	seg.mu.Lock()
	for i := range units {
		seg.Units[int(u0)+i].merge(&units[i])
	}
	if seg.hist {
		top := int(min(maxD, histCap-1))
		if len(seg.Hist) <= top {
			seg.Hist = append(seg.Hist, make([]uint64, top+1-len(seg.Hist))...)
		}
		for k := range w.hist {
			c := w.hist[k][:top+1]
			h := seg.Hist[:len(c)]
			for d, x := range c {
				h[d] += uint64(x)
			}
			clear(c)
		}
		if d == nil {
			seg.Hist[0] += uint64(te - ts)
		}
		if len(w.hi) > 0 {
			if seg.HistHi == nil {
				seg.HistHi = make(map[uint32]uint64, len(w.hi))
			}
			for d, c := range w.hi {
				seg.HistHi[d] += c
			}
			clear(w.hi)
		}
	}
	seg.MaxDepth = max(seg.MaxDepth, maxD)
	seg.Reads += w.reads
	seg.NoIdent += w.noIdent
	seg.NoQual += w.noQual
	seg.MapQ255 += w.mapq255
	seg.mu.Unlock()
}

// countDepths adds the depths d, none above maxD, to the histogram. Runs of
// equal depths are common; four tables in turn keep one increment from waiting
// for the one before.
func (w *worker) countDepths(d []int32, maxD uint32) {
	if w.hist == nil {
		w.hist = new([4][histCap + 1]uint32)
	}
	h := w.hist
	if maxD < histCap {
		for len(d) >= 4 {
			h[0][uint16(d[0])]++
			h[1][uint16(d[1])]++
			h[2][uint16(d[2])]++
			h[3][uint16(d[3])]++
			d = d[4:]
		}
	}
	for _, v := range d {
		if uint32(v) < histCap {
			h[0][uint16(v)]++
		} else {
			w.addHi(uint32(v))
		}
	}
}

func (w *worker) addHi(d uint32) {
	if w.hi == nil {
		w.hi = make(map[uint32]uint64)
	}
	w.hi[d]++
}

// Compute fills the given segments.
func (bf *BamFile) Compute(ctx context.Context, segs []*Segment, flt Filter, threads int, prog *Progress) error {
	errs, err := ComputeMulti(ctx, []FileSegs{{bf, segs}}, flt, threads, prog)
	if err != nil {
		return err
	}
	return errs[bf]
}

// FileSegs are the segments to fill from one file.
type FileSegs struct {
	File *BamFile
	Segs []*Segment
}

// ComputeMulti fills the segments of several files with one pool of
// workers, so that small regions of many samples still use all threads.
// A failing file does not stop the others: its error is in the map.
func ComputeMulti(ctx context.Context, jobs []FileSegs, flt Filter, threads int, prog *Progress) (map[*BamFile]error, error) {
	if threads < 1 {
		threads = limits().threads
	}
	errs := map[*BamFile]error{}
	var mu sync.Mutex
	// with summary tiles (viewer): first make those that are missing
	all := map[tileKey]*tile{}
	fromTiles := map[*BamFile]bool{}
	if tiles != nil {
		var runs []tileRun
		var held int64
		for _, j := range jobs {
			if flt.MinBaseQ > 0 {
				break
			}
			if r, size, ok := tilesFor(j.File, j.Segs, flt.tileParts(), threads, all); ok && held+size <= tiles.max {
				fromTiles[j.File] = true
				held += size
				runs = append(runs, r...)
			}
		}
		if len(runs) > 0 {
			if prog != nil {
				for _, r := range runs {
					prog.addTotal(r.cbytes + 1)
				}
			}
			failed, err := makeRuns(ctx, runs, threads, prog, all)
			if err != nil {
				return errs, err
			}
			for f, e := range failed {
				delete(fromTiles, f)
				if e != nil {
					errs[f] = e
				}
			}
		}
	}
	var tasks []*task
	for _, j := range jobs {
		if len(j.Segs) == 0 || errs[j.File] != nil {
			continue
		}
		// size tasks as if this file were alone: small views still split
		ts, err := j.File.makeTasks(j.Segs, threads, 0)
		if err != nil {
			errs[j.File] = err
			continue
		}
		if fromTiles[j.File] {
			for _, t := range ts {
				t.cbytes, t.proof = 0, nil
				t.tiles = pick(all, j.File.ID, t.seg.Tid, t.ts, t.te)
			}
		}
		tasks = append(tasks, ts...)
	}
	if len(tasks) == 0 {
		return errs, ctx.Err()
	}
	var total int64
	for _, t := range tasks {
		total += t.cbytes + 1
	}
	if blkCache.tooBig(total) {
		for _, t := range tasks {
			t.bulk = true
		}
	}
	if prog != nil {
		prog.addTotal(total)
	}
	err := runTasks(ctx, tasks, threads, func(w *worker, t *task) error {
		mu.Lock()
		failed := errs[t.file] != nil
		mu.Unlock()
		if failed {
			return nil
		}
		w.attach(t.file)
		empty := t.tiles == nil && len(t.chunks) == 0
		var err error
		if t.tiles != nil {
			w.fillTiles(t, &flt, t.tiles)
		} else if empty {
			w.reads, w.noIdent, w.mapq255, w.noQual = 0, 0, 0, 0
			err = w.none(t.proof)
		} else {
			err = w.timeFill(t, &flt)
		}
		if err != nil {
			mu.Lock()
			if errs[t.file] == nil {
				errs[t.file] = err
			}
			mu.Unlock()
			return nil
		}
		var t0 time.Time
		if prof.on {
			t0 = time.Now()
		}
		if empty {
			w.reduce(t, nil)
		} else {
			n := int(t.te - t.ts)
			cumsum(w.diff[:n], w.diff[:n], 0)
			w.reduce(t, w.diff)
		}
		if prof.on {
			prof.tReduce.Add(int64(time.Since(t0)))
		}
		w.flushProf()
		if prog != nil {
			prog.add(t.cbytes + 1)
		}
		return nil
	}, tasks[0].file)
	if err != nil {
		return errs, err
	}
	for _, j := range jobs {
		if errs[j.File] == nil {
			if err := settleAll(tasks, j.File); err != nil {
				errs[j.File] = err
			}
		}
		for _, s := range j.Segs {
			if s.spanning {
				for i := range s.Units {
					u := &s.Units[i]
					if u.len > 0 {
						m := float32(float64(u.sum) / float64(u.len))
						u.minM, u.maxM = m, m
					}
				}
			}
		}
	}
	return errs, nil
}

func runTasks(ctx context.Context, tasks []*task, threads int, fn func(*worker, *task) error, bf *BamFile) error {
	var next atomic.Int64
	var firstErr error
	var once sync.Once
	var wg sync.WaitGroup
	nw := min(threads, len(tasks))
	ahead := newTasksAhead(len(tasks), func(i int, need func(*BamFile, []Chunk)) {
		if t := tasks[i]; t.tiles == nil && t.file != nil {
			need(t.file, t.chunks)
		} else if t.tiles == nil {
			need(bf, t.chunks)
		}
	})
	for i := 0; i < nw; i++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			w := getWorker(bf)
			defer putWorker(w)
			for {
				k := int(next.Add(1) - 1)
				if k >= len(tasks) || ctx.Err() != nil {
					return
				}
				ahead.begin(k)
				if err := fn(w, tasks[k]); err != nil {
					once.Do(func() { firstErr = err })
					next.Store(int64(len(tasks)))
					return
				}
			}
		}()
	}
	wg.Wait()
	if firstErr != nil {
		return firstErr
	}
	return ctx.Err()
}

// ---------------------------------------------------------------------------
// Statistics derived from the per-base histogram.

type Threshold struct {
	X   int     `json:"x"`
	Pct float64 `json:"pct"`
}

type RegionStats struct {
	Length     int64       `json:"length"`
	Covered    int64       `json:"covered"`
	Total      uint64      `json:"total"`
	Coverage   float64     `json:"coverage"`
	Mean       float64     `json:"mean"`
	Median     float64     `json:"median"`
	P10        float64     `json:"p10"`
	P90        float64     `json:"p90"`
	Min        uint32      `json:"min"`
	Max        uint32      `json:"max"`
	SD         float64     `json:"sd"`
	Uniformity float64     `json:"uniformity"` // % bases >= 0.2 x mean
	Thresholds []Threshold `json:"thresholds"`
	Reads      uint64      `json:"reads"`
	NoIdent    uint64      `json:"noIdent,omitempty"` // reads without NM etc. while MinIdent is set
	NoQual     uint64      `json:"noQual,omitempty"`  // reads without base qualities while MinBaseQ is set
	MapQ255    uint64      `json:"mapq255,omitempty"` // reads with MAPQ 255 while a MAPQ threshold is set
	DistWidth  int         `json:"distWidth"`
	Dist       []float64   `json:"dist"` // fraction of bases per depth bucket
}

func StatsFromSegments(segs []*Segment) RegionStats {
	var st RegionStats
	var h depthHist
	n := 0
	for _, s := range segs {
		n = max(n, len(s.Hist))
	}
	h.dense = make([]uint64, n)
	for _, s := range segs {
		st.Length += s.End - s.Start
		st.Reads += s.Reads
		st.NoIdent += s.NoIdent
		st.NoQual += s.NoQual
		st.MapQ255 += s.MapQ255
		st.Max = max(st.Max, s.MaxDepth)
		for i := range s.Units {
			st.Total += s.Units[i].sum
			st.Covered += int64(s.Units[i].cov)
		}
		for d, c := range s.Hist {
			h.dense[d] += c
		}
		h.addHi(s.HistHi)
	}
	h.finish()
	if st.Length == 0 {
		return st
	}
	L := float64(st.Length)
	st.Mean = float64(st.Total) / L
	st.Coverage = 100 * float64(st.Covered) / L
	var sq float64
	h.each(func(d uint32, c uint64) {
		sq += float64(c) * float64(d) * float64(d)
	})
	st.SD = math.Sqrt(math.Max(0, sq/L-st.Mean*st.Mean))
	pct := func(p float64) float64 {
		if v, ok := h.quantile(p, st.Length); ok {
			return float64(v)
		}
		return float64(st.Max)
	}
	st.Median, st.P10, st.P90 = pct(0.5), pct(0.1), pct(0.9)
	if v, ok := h.min(); ok {
		st.Min = v
	}
	atLeast := func(x float64) float64 {
		return 100 * float64(h.atLeast(x)) / L
	}
	for _, x := range []int{1, 5, 10, 20, 30, 50, 100} {
		st.Thresholds = append(st.Thresholds, Threshold{x, atLeast(float64(x))})
	}
	st.Uniformity = atLeast(0.2 * st.Mean)
	// distribution for plotting: up to 100 buckets covering ~99.5% of bases
	top := pct(0.995)
	wdt := int(math.Ceil((top + 1) / 100))
	if wdt < 1 {
		wdt = 1
	}
	nb := int(top)/wdt + 2
	st.DistWidth = wdt
	st.Dist = make([]float64, nb)
	h.each(func(d uint32, c uint64) {
		b := int(d) / wdt
		if b >= nb {
			b = nb - 1
		}
		st.Dist[b] += float64(c) / L
	})
	return st
}

// depthHist is an exact depth histogram: dense counts below histCap and a
// sorted sparse list above.
type depthHist struct {
	dense []uint64
	hiMap map[uint32]uint64
	hi    []hiCount
}

type hiCount struct {
	d uint32
	c uint64
}

func (h *depthHist) addHi(m map[uint32]uint64) {
	if len(m) == 0 {
		return
	}
	if h.hiMap == nil {
		h.hiMap = make(map[uint32]uint64, len(m))
	}
	for d, c := range m {
		h.hiMap[d] += c
	}
}

func (h *depthHist) finish() {
	h.hi = h.hi[:0]
	for d, c := range h.hiMap {
		h.hi = append(h.hi, hiCount{d, c})
	}
	sort.Slice(h.hi, func(i, j int) bool { return h.hi[i].d < h.hi[j].d })
}

// each visits the non-zero counts in increasing depth order.
func (h *depthHist) each(fn func(d uint32, c uint64)) {
	for d, c := range h.dense {
		if c > 0 {
			fn(uint32(d), c)
		}
	}
	for _, x := range h.hi {
		fn(x.d, x.c)
	}
}

// quantile is the nearest-rank p-quantile of n bases (rank ceil(p*n), >= 1).
func (h *depthHist) quantile(p float64, n int64) (uint32, bool) {
	target := uint64(math.Ceil(p * float64(n)))
	if target < 1 {
		target = 1
	}
	var cum uint64
	for d, c := range h.dense {
		cum += c
		if cum >= target {
			return uint32(d), true
		}
	}
	for _, x := range h.hi {
		cum += x.c
		if cum >= target {
			return x.d, true
		}
	}
	return 0, false
}

func (h *depthHist) min() (uint32, bool) {
	for d, c := range h.dense {
		if c > 0 {
			return uint32(d), true
		}
	}
	if len(h.hi) > 0 {
		return h.hi[0].d, true
	}
	return 0, false
}

// atLeast counts bases with depth >= x.
func (h *depthHist) atLeast(x float64) uint64 {
	var n uint64
	start := max(int(math.Ceil(x)), 0)
	for d := start; d < len(h.dense); d++ {
		n += h.dense[d]
	}
	for _, e := range h.hi {
		if float64(e.d) >= x {
			n += e.c
		}
	}
	return n
}
