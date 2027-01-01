package main

// Summary tiles. The viewer computes the same region again and again: with
// another filter, another window size, a little further to the left. What
// depth needs to know of an alignment is little - start, MAPQ, flag, blocks -
// and does not depend on the filter. A tile holds it for the alignments of
// 128 kb of reference, in 8 bytes for most of them, and depth comes from the
// tiles 20 times faster than from the BAM.
//
// The result is the same as that of worker.fill, which reads the BAM, for
// every filter but base quality (then the tiles are not used). Tiles are
// made for whole requests that fit the memory set aside for them; larger ones
// read the BAM as before.

import (
	"container/list"
	"context"
	"encoding/binary"
	"hash/maphash"
	"math"
	"slices"
	"sort"
	"sync"
	"time"
	"unsafe"
)

const (
	tileShift = 17
	tileSize  = 1 << tileShift
)

// An alignment in a tile (uint64):
//
//	[16:0]  start, relative to the tile
//	[24:17] MAPQ
//	[32:25] number of its flag in tile.flags
//	[33]    0: one block, of [63:34] bases; 1: the CIGAR is at ops[63:34]
//
// A CIGAR in ops is the number of operations and the operations, as in BAM,
// but without those that do not move along the reference, and with M for =
// and X; adjoining M are one.
const (
	recMapQ = tileShift
	recFlag = recMapQ + 8
	recOps  = recFlag + 8
	recLen  = recOps + 1
)

type tileKey struct {
	file uint64
	tid  int32
	idx  int32 // start / tileSize
}

// tile summarizes the alignments that overlap a stretch of reference, in
// file order: first those that start before it, then the others.
type tile struct {
	key     tileKey
	carry   []tileCarry // start before the tile
	recs    []uint64
	ops     []uint32
	flags   []uint16
	quals   []tileQual // for carry and recs, if asked for
	pairs   []tilePair
	has     tileParts
	mapq255 bool  // some MAPQ are 255
	span    int64 // longest reach of recs on the reference
}

type tileCarry struct {
	pos int64
	rec uint64 // without the start
}

// tileParts are the parts of a tile that not every filter needs.
type tileParts uint8

const (
	tileQuals tileParts = 1 << iota // for identity, length and unique-read filters
	tilePairs                       // for the overlap of mates
	tileIdent                       // the identity in tileQuals is there, too
)

// tileQual holds what qualPass looks at.
type tileQual struct {
	id     float64 // identity
	alen   int32   // aligned read bases
	idKind uint8   // 0: identity unknown, 1: exact, 2: from the de tag
	unique bool
}

// identityFails is the function of this name for the alignment.
func (q *tileQual) identityFails(minID float64) (fail, unknown bool) {
	switch q.idKind {
	case 0:
		return false, true
	case 2:
		minID -= deTolerance
	}
	return q.id < minID, false
}

// tilePair is for finding mates. id is a 64-bit hash of the key (name and
// read group), or 0 if no mate can be found under any filter.
type tilePair struct {
	id    uint64
	mpos  int32
	first bool // starts first, and its mate starts within it
}

var pairSeed = maphash.MakeSeed()

func (t *tile) size() int64 {
	return int64(unsafe.Sizeof(*t)) + int64(len(t.carry))*16 + int64(len(t.recs))*8 + int64(len(t.ops))*4 +
		int64(len(t.flags))*2 + int64(len(t.quals))*int64(unsafe.Sizeof(tileQual{})) + int64(len(t.pairs))*int64(unsafe.Sizeof(tilePair{})) + 200
}

func (f *Filter) tileParts() (p tileParts) {
	if f.needQual() {
		p |= tileQuals
	}
	if f.NoOverlap {
		p |= tilePairs
	}
	if f.MinIdent > 0 {
		p |= tileIdent
	}
	return
}

// cramNeed returns what has to be decoded for the parts. Only the identity
// can need the reference sequence.
func (p tileParts) cramNeed() (n cramNeed) {
	if p&tileQuals != 0 {
		n |= cnTags
	}
	if p&tileIdent != 0 {
		n |= cnTags | cnNM
	}
	if p&tilePairs != 0 {
		n |= cnPair | cnMate | cnRG
	}
	return
}

// ---------------------------------------------------------------------------
// Cache

// tileStore keeps the tiles used last, up to max bytes.
type tileStore struct {
	mu           sync.Mutex
	m            map[tileKey]*list.Element
	lru          list.List
	bytes, max   int64
	hits, misses int64
}

// tiles is the store of the viewer, nil in the other commands.
var tiles *tileStore

func newTileStore(max int64) *tileStore {
	if max <= 0 {
		return nil
	}
	return &tileStore{m: map[tileKey]*list.Element{}, max: max}
}

// get returns a tile with at least the parts need.
func (s *tileStore) get(k tileKey, need tileParts) *tile {
	s.mu.Lock()
	defer s.mu.Unlock()
	if el := s.m[k]; el != nil {
		if t := el.Value.(*tile); t.has&need == need {
			s.lru.MoveToFront(el)
			s.hits++
			return t
		}
	}
	s.misses++
	return nil
}

// parts returns the parts of a tile in the store.
func (s *tileStore) parts(k tileKey) tileParts {
	s.mu.Lock()
	defer s.mu.Unlock()
	if el := s.m[k]; el != nil {
		return el.Value.(*tile).has
	}
	return 0
}

func (s *tileStore) put(t *tile) {
	s.mu.Lock()
	defer s.mu.Unlock()
	if el := s.m[t.key]; el != nil {
		s.bytes += t.size() - el.Value.(*tile).size()
		el.Value = t
		s.lru.MoveToFront(el)
	} else {
		s.m[t.key] = s.lru.PushFront(t)
		s.bytes += t.size()
	}
	for s.bytes > s.max && s.lru.Len() > 1 {
		s.remove(s.lru.Back())
	}
}

func (s *tileStore) remove(el *list.Element) {
	t := el.Value.(*tile)
	s.lru.Remove(el)
	delete(s.m, t.key)
	s.bytes -= t.size()
}

// dropFile forgets the tiles of a file (closed or changed on disk).
func (s *tileStore) dropFile(file uint64) {
	if s == nil {
		return
	}
	s.mu.Lock()
	defer s.mu.Unlock()
	for k, el := range s.m {
		if k.file == file {
			s.remove(el)
		}
	}
}

func (s *tileStore) stats() (n int, bytes, hits, misses int64) {
	if s == nil {
		return
	}
	s.mu.Lock()
	defer s.mu.Unlock()
	return s.lru.Len(), s.bytes, s.hits, s.misses
}

// find returns the tiles covering [ts, te), or nil if one is missing.
func (s *tileStore) find(file uint64, tid int, ts, te int64, need tileParts) []*tile {
	out := make([]*tile, 0, (te-1)>>tileShift-ts>>tileShift+1)
	for i := ts >> tileShift; i <= (te-1)>>tileShift; i++ {
		t := s.get(tileKey{file, int32(tid), int32(i)}, need)
		if t == nil {
			return nil
		}
		out = append(out, t)
	}
	return out
}

// ---------------------------------------------------------------------------
// Making tiles from the BAM

// tileMaker collects the alignments of one tile.
type tileMaker struct {
	carry  []tileCarry
	cq     []tileQual
	cp     []tilePair
	recs   []uint64
	rq     []tileQual
	rp     []tilePair
	ops    []uint32
	flags  []uint16
	m255   bool
	span   int64
	failed bool // more than 256 different flags
}

func (m *tileMaker) reset() {
	*m = tileMaker{carry: m.carry[:0], cq: m.cq[:0], cp: m.cp[:0], recs: m.recs[:0], rq: m.rq[:0], rp: m.rp[:0], ops: m.ops[:0], flags: m.flags[:0]}
}

// flagID returns the number of a flag.
func (m *tileMaker) flagID(f uint16) uint64 {
	for i, x := range m.flags {
		if x == f {
			return uint64(i)
		}
	}
	if len(m.flags) == 256 {
		m.failed = true
		return 0
	}
	m.flags = append(m.flags, f)
	return uint64(len(m.flags) - 1)
}

// shape returns the block part of a record.
func (m *tileMaker) shape(ops []uint32) uint64 {
	if len(ops) == 1 && ops[0]&15 == cMatch {
		return uint64(ops[0]>>4) << recLen
	}
	at := len(m.ops)
	m.ops = append(append(m.ops, uint32(len(ops))), ops...)
	return uint64(at)<<recLen | 1<<recOps
}

func (m *tileMaker) finish(k tileKey, has tileParts) *tile {
	t := &tile{key: k, has: has, mapq255: m.m255, span: m.span,
		carry: append([]tileCarry(nil), m.carry...), recs: append([]uint64(nil), m.recs...),
		ops: append([]uint32(nil), m.ops...), flags: append([]uint16(nil), m.flags...)}
	if has&tileQuals != 0 {
		t.quals = append(append(make([]tileQual, 0, len(m.cq)+len(m.rq)), m.cq...), m.rq...)
	}
	if has&tilePairs != 0 {
		t.pairs = append(append(make([]tilePair, 0, len(m.cp)+len(m.rp)), m.cp...), m.rp...)
	}
	return t
}

// refOps reduces a CIGAR to what moves along the reference. end is the end
// of the alignment; blocks is false if it can never count.
func refOps(dst []uint32, pos int64, cig []byte) (ops []uint32, end int64, blocks bool) {
	end = pos
	for i := 0; i+4 <= len(cig); i += 4 {
		c := binary.LittleEndian.Uint32(cig[i:])
		l := c >> 4
		if l == 0 {
			continue
		}
		switch c & 15 {
		case cMatch, cEqual, cDiff:
			blocks = true
			if k := len(dst) - 1; k >= 0 && dst[k]&15 == cMatch && dst[k]>>4+l < 1<<28 {
				dst[k] += l << 4
			} else {
				dst = append(dst, l<<4|cMatch)
			}
		case cDel:
			blocks = true // if deletions count
			dst = append(dst, l<<4|cDel)
		case cRefSkip:
			dst = append(dst, l<<4|cRefSkip)
		default:
			continue
		}
		end += int64(l)
	}
	return dst, end, blocks
}

// makeTiles reads the alignments of the tiles i0 ... i1-1 of a reference.
// It returns nil without an error if they cannot be summarized.
func (w *worker) makeTiles(tid int, i0, i1 int64, need tileParts) ([]*tile, error) {
	bf := w.file
	if bf.cram == nil && need&tileQuals != 0 {
		need |= tileIdent // costs nothing in a BAM file
	}
	ts, te := i0<<tileShift, i1<<tileShift
	n := int(i1 - i0)
	for len(w.makers) < n {
		w.makers = append(w.makers, new(tileMaker))
	}
	makers := w.makers[:n]
	for _, m := range makers {
		m.reset()
	}
	// mates: a record can only find one if an earlier one said that its mate
	// starts here (low bits of the position; more is found out later)
	var starts [1 << 10]uint64
	rgKey := bf.MultiRG
	var key []byte
	pair := func(rec []byte, flag uint16, pos, end int64) (p tilePair) {
		if flag&fPaired == 0 || flag&(fSecondary|fSupp) != 0 {
			return
		}
		p.mpos = int32(le32(rec[24:]))
		mpos := int64(p.mpos)
		p.first = flag&fMateUnmap == 0 && int(int32(le32(rec[20:]))) == tid && mpos >= pos && mpos < end
		if !p.first && starts[pos>>6&1023]>>(pos&63)&1 == 0 {
			return
		}
		if p.first {
			starts[mpos>>6&1023] |= 1 << (mpos & 63)
		}
		key = mateKey(key[:0], rec, rgKey)
		p.id = max(maphash.Bytes(pairSeed, key), 1)
		return
	}
	stop := false
	var ops []uint32
	cb := func(rec []byte, _ uint64) bool {
		if rt := int(int32(le32(rec))); rt != tid {
			stop = rt > tid || rt < 0
			return !stop
		}
		pos := int64(int32(le32(rec[4:])))
		if pos >= te {
			stop = true
			return false
		}
		cig, ok := recordCigar(rec)
		if !ok {
			return true
		}
		var end int64
		if ops, end, ok = refOps(ops[:0], pos, cig); !ok || pos < ts && end <= ts {
			return true
		}
		flag, mq := le16(rec[14:]), rec[9]
		var q tileQual
		if need&tileQuals != 0 {
			cs := cigarStats(cig)
			tags := readQualTags(auxData(rec))
			q.alen = int32(min(cs.aln+cs.ins, math.MaxInt32))
			q.unique = uniqueTags(&tags)
			if id, known := identity(&cs, &tags); known {
				q.id, q.idKind = id, 1
				if !tags.hasNM && cs.hasM && tags.hasDe {
					q.idKind = 2
				}
			}
		}
		var p tilePair
		if need&tilePairs != 0 {
			p = pair(rec, flag, pos, end)
		}
		j := pos>>tileShift - i0 // the tile it starts in
		if j >= 0 {
			m := makers[j]
			m.recs = append(m.recs, uint64(pos&(tileSize-1))|uint64(mq)<<recMapQ|m.flagID(flag)<<recFlag|m.shape(ops))
			m.span = max(m.span, end-pos)
			m.m255 = m.m255 || mq == 255
			if need&tileQuals != 0 {
				m.rq = append(m.rq, q)
			}
			if need&tilePairs != 0 {
				m.rp = append(m.rp, p)
			}
		}
		// and those it reaches
		for j = max(j+1, 0); j < int64(n) && (i0+j)<<tileShift < end; j++ {
			m := makers[j]
			m.carry = append(m.carry, tileCarry{pos, uint64(mq)<<recMapQ | m.flagID(flag)<<recFlag | m.shape(ops)})
			m.m255 = m.m255 || mq == 255
			if need&tileQuals != 0 {
				m.cq = append(m.cq, q)
			}
			if need&tilePairs != 0 {
				m.cp = append(m.cp, p)
			}
		}
		return true
	}
	chunks := bf.index().Query(tid, ts, te)
	w.rr.share, w.rr.near = nil, bf.index().nearEnd(tid, te)
	w.rr.bulk = true // the tiles are kept, not the blocks
	w.rr.need = need.cramNeed()
	defer func() { w.rr.near, w.rr.bulk, w.rr.need = 0, false, cnAll }()
	p := &proof{tid: int32(tid), ts: ts, te: te, chunks: chunks}
	bf.prove([]*proof{p})
	if err := w.rr.read(p, &stop, func(beg, end uint64) error { return w.rr.scan(beg, end, cb) }); err != nil {
		return nil, err
	}
	out := make([]*tile, n)
	for j, m := range makers {
		if m.failed {
			return nil, nil
		}
		out[j] = m.finish(tileKey{bf.ID, int32(tid), int32(i0 + int64(j))}, need)
	}
	return out, nil
}

// tileRun is a number of consecutive tiles to make.
type tileRun struct {
	file   *BamFile
	tid    int
	i0, i1 int64
	need   tileParts
	cbytes int64
}

// tilesFor plans the tiles that the segments of a file need: those in the
// store go to all, which keeps them for the request, the others to runs. size
// is the number of bytes of both. ok is false if tiles are not to be used.
func tilesFor(bf *BamFile, segs []*Segment, need tileParts, threads int, all map[tileKey]*tile) (runs []tileRun, size int64, ok bool) {
	ix := bf.index()
	if tiles == nil || ix == nil {
		return nil, 0, false
	}
	missing := int64(0)
	var idx []tileKey
	for _, s := range segs {
		for i := s.Start >> tileShift; i <= (s.End-1)>>tileShift; i++ {
			k := tileKey{bf.ID, int32(s.Tid), int32(i)}
			if all[k] != nil {
				continue
			}
			if t := tiles.get(k, need); t != nil {
				all[k] = t
				size += t.size()
				continue
			}
			idx = append(idx, k)
			missing++
		}
	}
	if missing == 0 {
		return nil, size, true
	}
	sort.Slice(idx, func(a, b int) bool {
		if idx[a].tid != idx[b].tid {
			return idx[a].tid < idx[b].tid
		}
		return idx[a].idx < idx[b].idx
	})
	idx = slices.Compact(idx)
	most := min(max(missing/int64(threads*4), 1), 16)
	var cbytes int64
	for i := 0; i < len(idx); {
		j := i + 1
		// parts made for other filters are kept
		has := tiles.parts(idx[i])
		for j < len(idx) && int64(j-i) < most && idx[j].tid == idx[i].tid && idx[j].idx == idx[j-1].idx+1 {
			has |= tiles.parts(idx[j])
			j++
		}
		r := tileRun{file: bf, tid: int(idx[i].tid), i0: int64(idx[i].idx), i1: int64(idx[j-1].idx) + 1, need: need | has}
		r.cbytes = chunkBytes(ix.Query(r.tid, r.i0<<tileShift, r.i1<<tileShift))
		// a compressed record takes 50 bytes or more, a summary 8; quality
		// attributes 24 more, mates 8
		cb := r.cbytes
		if r.file.cram != nil {
			cb *= 3
		}
		e := cb / 5
		if r.need&tileQuals != 0 {
			e += cb / 2
		}
		if r.need&tilePairs != 0 {
			e += cb / 5
		}
		size += e
		cbytes += r.cbytes
		runs = append(runs, r)
		i = j
	}
	// a small view of deep data: do not read much more than is shown
	if cbytes > 8<<20 {
		var direct int64
		for _, s := range segs {
			direct += chunkBytes(ix.Query(s.Tid, s.Start, s.End))
		}
		if cbytes > 4*direct {
			return nil, 0, false
		}
	}
	return runs, size, true
}

// makeRuns makes tiles in parallel and adds them to the store and to all.
func makeRuns(ctx context.Context, runs []tileRun, threads int, prog *Progress, all map[tileKey]*tile) (failed map[*BamFile]error, err error) {
	failed = map[*BamFile]error{}
	var mu sync.Mutex
	tasks := make([]*task, len(runs))
	for i, r := range runs {
		tasks[i] = &task{file: r.file, ts: int64(i)}
	}
	if len(runs) == 0 {
		return failed, ctx.Err()
	}
	err = runTasks(ctx, tasks, threads, func(w *worker, t *task) error {
		r := &runs[t.ts]
		mu.Lock()
		_, bad := failed[r.file]
		mu.Unlock()
		if bad {
			return nil
		}
		w.attach(r.file)
		var t0 time.Time
		var r0, i0 int64
		if prof.on {
			t0, r0, i0 = time.Now(), w.rr.br.tRead, w.rr.tInflate
		}
		ts, err := w.makeTiles(r.tid, r.i0, r.i1, r.need)
		if prof.on {
			prof.tParse.Add(int64(time.Since(t0)) - (w.rr.br.tRead - r0) - (w.rr.tInflate - i0))
		}
		w.flushProf()
		mu.Lock()
		if err != nil || ts == nil {
			failed[r.file] = err // nil: use the BAM
		}
		for _, t := range ts {
			all[t.key] = t
		}
		mu.Unlock()
		for _, t := range ts {
			tiles.put(t)
		}
		if prog != nil {
			prog.add(r.cbytes + 1)
		}
		return nil
	}, runs[0].file)
	return failed, err
}

// tilesOf returns the tiles of a file that the segments need, or nil if
// tiles are not to be used. It makes those that are missing.
func tilesOf(ctx context.Context, bf *BamFile, segs []*Segment, need tileParts, threads int, prog *Progress) (map[tileKey]*tile, error) {
	all := map[tileKey]*tile{}
	runs, size, ok := tilesFor(bf, segs, need, threads, all)
	if !ok || size > tiles.max {
		return nil, nil
	}
	if len(runs) == 0 {
		return all, nil
	}
	if prog != nil {
		for _, r := range runs {
			prog.addTotal(r.cbytes + 1)
		}
	}
	failed, err := makeRuns(ctx, runs, threads, prog, all)
	if err != nil {
		return nil, err
	}
	if e, bad := failed[bf]; bad {
		return nil, e
	}
	return all, nil
}

// pick returns the tiles of positions [ts, te) of a reference.
func pick(all map[tileKey]*tile, file uint64, tid int, ts, te int64) (tl []*tile) {
	for i := ts >> tileShift; i <= (te-1)>>tileShift; i++ {
		tl = append(tl, all[tileKey{file, int32(tid), int32(i)}])
	}
	return tl
}

// eachAlignment calls fn for the alignments that reach positions [ts, te), and
// maybe some more, in file order: with the start, the record (without the
// start), the tile it is in and its number there.
func eachAlignment(tl []*tile, ts, te int64, fn func(pos int64, r uint64, t *tile, i int)) {
	for k, t := range tl {
		if k == 0 {
			for i, c := range t.carry {
				fn(c.pos, c.rec, t, i)
			}
		}
		base := int64(t.key.idx) << tileShift
		i := 0
		if lo := ts - t.span; lo > base { // the others end before
			i = sort.Search(len(t.recs), func(i int) bool { return base+int64(t.recs[i]&(tileSize-1)) >= lo })
		}
		for ; i < len(t.recs); i++ {
			pos := base + int64(t.recs[i]&(tileSize-1))
			if pos >= te {
				break
			}
			fn(pos, t.recs[i], t, len(t.carry)+i)
		}
	}
}

// ---------------------------------------------------------------------------
// Depth from tiles

// bytesOf returns the operations of a tile as the bytes of a BAM record.
func bytesOf(ops []uint32) []byte {
	if len(ops) == 0 {
		return nil
	}
	return unsafe.Slice((*byte)(unsafe.Pointer(&ops[0])), 4*len(ops))
}

// fillTiles is fill with tiles instead of the BAM: they cover the task.
func (w *worker) fillTiles(t *task, flt *Filter, tl []*tile) {
	n := int(t.te - t.ts)
	if cap(w.diff) < n+1 {
		w.diff = make([]int32, n+1)
	}
	diff := w.diff[:n+1]
	clear(diff)
	w.reads, w.noIdent, w.mapq255, w.noQual = 0, 0, 0, 0
	ts, te := t.ts, t.te
	first := ts // alignments from here on are counted as reads by this task
	switch {
	case t.exact != nil:
		first = math.MaxInt64 // t.owns tells
	case ts == t.seg.Start:
		first = math.MinInt64
	}
	own := func(pos, end int64) bool { return pos >= first || t.exact != nil && t.owns(pos, end) }
	excl, incl, minQ := flt.flagsAndMapQ()
	var ops cigarOps
	ops.init(flt.CountDel)
	plain := !flt.needQual() && !flt.NoOverlap
	if flt.NoOverlap {
		if w.mates == nil {
			w.mates = map[uint64]mateRec{}
		}
		clear(w.mates)
	}
	at := func(x int64) int64 { return min(max(x, 0), int64(n)) }
	reads := uint64(0)
	for k, tl := range tl {
		var ok [256]bool
		for i, f := range tl.flags {
			ok[i] = f&excl == 0 && f&incl == incl
		}
		simple := plain && !(minQ > 0 && tl.mapq255)
		// one alignment
		one := func(pos int64, r uint64, i int) {
			if !ok[r>>recFlag&255] || int(r>>recMapQ&255) < minQ {
				return
			}
			if !simple {
				w.tileRecord(diff, ts, te, own, pos, r, tl, i, flt, minQ, &ops)
				return
			}
			if r>>recOps&1 == 0 {
				if e := pos + int64(r>>recLen); e > ts {
					diff[at(pos-ts)]++
					diff[at(e-ts)]--
					if own(pos, e) {
						reads++
					}
				}
				return
			}
			if e := ops.add(diff, pos-ts, tl.cigar(r)); e > 0 && own(pos, ts+e) {
				reads++
			}
		}
		if k == 0 {
			for i, c := range tl.carry {
				one(c.pos, c.rec, i)
			}
		}
		base := int64(tl.key.idx) << tileShift
		recs := tl.recs
		i := 0
		if lo := ts - tl.span; lo > base { // the others end before the task
			i = sort.Search(len(recs), func(i int) bool { return base+int64(recs[i]&(tileSize-1)) >= lo })
		}
		for ; i < len(recs); i++ {
			r := recs[i]
			pos := base + int64(r&(tileSize-1))
			if pos >= te {
				break
			}
			if simple && r>>recOps&1 == 0 && pos >= ts && t.exact == nil {
				if x := pos - ts; ok[r>>recFlag&255] && int(r>>recMapQ&255) >= minQ {
					e := min(x+int64(r>>recLen), int64(n))
					if e > 0 {
						diff[x]++
						diff[e]--
						reads++
					}
				}
				continue
			}
			one(pos, r, len(tl.carry)+i)
		}
	}
	w.reads += reads
}

// cigar returns the operations of a record that has more than one block.
func (t *tile) cigar(r uint64) []byte {
	i := r >> recLen
	return bytesOf(t.ops[i+1 : i+1+uint64(t.ops[i])])
}

// tileRecord adds one alignment that passed the flag and MAPQ filters, i-th
// of its tile, with the rules of worker.fill.
func (w *worker) tileRecord(diff []int32, ts, te int64, own func(pos, end int64) bool, pos int64, r uint64, tl *tile, i int, flt *Filter, minQ int, ops *cigarOps) {
	unknown := false
	if flt.needQual() {
		q := &tl.quals[i]
		if flt.MinLen > 0 && int64(q.alen) < int64(flt.MinLen) || flt.Unique && !q.unique {
			return
		}
		if flt.MinIdent > 0 {
			var fail bool
			if fail, unknown = q.identityFails(flt.MinIdent); fail {
				return
			}
		}
	}
	var x int64
	if r>>recOps&1 == 0 {
		x = pos + int64(r>>recLen)
		w.blocks = append(w.blocks[:0], span{pos, x})
	} else {
		w.blocks, x = refBlocks(w.blocks[:0], pos, tl.cigar(r), flt.CountDel)
	}
	bl := w.blocks
	none := len(bl) == 0 || spanEnd(bl) <= ts
	if none && !(flt.OverlapFirst && x > ts) { // else the mate has to know of it
		return
	}
	mq255 := minQ > 0 && r>>recMapQ&255 == 255
	dropU, drop255 := unknown && flt.NoIdentDrop, mq255 && flt.MapQ255Drop
	if !none && own(pos, spanEnd(bl)) {
		if unknown && !drop255 {
			w.noIdent++
		}
		if mq255 && !dropU {
			w.mapq255++
		}
		if !dropU && !drop255 {
			w.reads++
		}
	}
	if dropU || drop255 {
		return
	}
	for _, b := range bl {
		if s, e := max(b.s, ts), min(b.e, te); s < e {
			diff[s-ts]++
			diff[e-ts]--
		}
	}
	if !flt.NoOverlap {
		return
	}
	p := tl.pairs[i]
	if p.id == 0 {
		return
	}
	flag := tl.flags[r>>recFlag&255]
	mpos, end := int64(p.mpos), flag&(fRead1|fRead2)
	if mr, ok := w.mates[p.id]; ok && mr.readEnd != end && mr.mpos == pos && mr.pos == mpos {
		for _, a := range mr.blocks {
			for _, b := range bl {
				if s, e := max(a.s, b.s, ts), min(a.e, b.e, te); s < e {
					diff[s-ts]--
					diff[e-ts]++
				}
			}
		}
		delete(w.mates, p.id)
	} else if p.first {
		w.mates[p.id] = mateRec{blocks: flt.forMate(bl, pos, x), pos: pos, mpos: mpos, readEnd: end}
	}
}
