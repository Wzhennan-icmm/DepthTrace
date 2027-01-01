package main

// Several counting rules on one BAM in a single pass: every record is
// decoded once and evaluated under each rule, with the same decisions as
// worker.fill makes for one rule. scan builds on it.

import (
	"context"
	"fmt"
	"slices"
)

// blockShape is one way of turning a record into counted positions; rules
// that differ only in which reads they take share it.
type blockShape struct {
	del  bool
	bq   int
	ops  cigarOps
	done bool
	bl   []span   // the counted blocks, or
	set  []uint64 // with a minimum base quality: the counted positions
	bits bool     // set is used
	end  int64    // end of the last counted base (<= the start: none)
}

type multiRule struct {
	f          *Filter
	excl, incl uint16
	minQ       int
	shape      int
	needQ      bool
	pend       map[string]mateRec
	starts     *mateStarts
	d          []int32   // difference array of the task, then depths
	low        posCounts // of records with a minimum base quality
}

// ruleCounts are the reads of one rule: eligible ones, and those with an
// attribute that cannot be determined (kept or dropped by the rule).
type ruleCounts struct{ Reads, NoIdent, MapQ255, NoQual uint64 }

func (c *ruleCounts) add(x ruleCounts) {
	c.Reads += x.Reads
	c.NoIdent += x.NoIdent
	c.MapQ255 += x.MapQ255
	c.NoQual += x.NoQual
}

type multiWorker struct {
	rules  []multiRule
	shapes []blockShape
	key    []byte
	qset   []uint64

	// Most records count, and count the same, under all rules for which flag,
	// MAPQ and CIGAR decide: these go to one array, which is added to the
	// others at the end.
	all, plain, rest []int // indexes of the rules: every one, those rules, the others
	exAll, inAll     uint16
	qAll             int
	overlap          bool // some of them count the overlap of mates once
	common           []int32
}

func newMultiWorker(fs []Filter) *multiWorker {
	m := &multiWorker{}
	for i := range fs {
		f := &fs[i]
		r := multiRule{f: f, needQ: f.needQual(), shape: -1}
		r.excl, r.incl, r.minQ = f.flagsAndMapQ()
		if f.NoOverlap {
			r.pend, r.starts = map[string]mateRec{}, new(mateStarts)
		}
		for k, s := range m.shapes {
			if s.del == f.CountDel && s.bq == max(f.MinBaseQ, 0) {
				r.shape = k
			}
		}
		if r.shape < 0 {
			r.shape = len(m.shapes)
			sh := blockShape{del: f.CountDel, bq: max(f.MinBaseQ, 0)}
			sh.ops.init(f.CountDel)
			m.shapes = append(m.shapes, sh)
		}
		m.rules = append(m.rules, r)
		m.all = append(m.all, i)
	}
	// the plain rules: those of the shape that most of them have
	num := make([]int, len(m.shapes))
	for _, r := range m.rules {
		if !r.needQ && m.shapes[r.shape].bq == 0 {
			num[r.shape]++
		}
	}
	best := slices.Index(num, slices.Max(num))
	for i, r := range m.rules {
		if num[best] < 2 || r.needQ || r.shape != best {
			m.rest = append(m.rest, i)
			continue
		}
		m.plain = append(m.plain, i)
		m.exAll, m.inAll, m.qAll = m.exAll|r.excl, m.inAll|r.incl, max(m.qAll, r.minQ)
		m.overlap = m.overlap || r.f.NoOverlap
	}
	return m
}

// near tells whether the mate of a record may overlap it.
func (m *multiWorker) near(rec []byte, pos int64, flag uint16) bool {
	if flag&fPaired == 0 || flag&(fSecondary|fSupp) != 0 {
		return false
	}
	for _, i := range m.plain {
		if s := m.rules[i].starts; s != nil && s.has(pos) {
			return true
		}
	}
	if flag&fMateUnmap != 0 || le32(rec[20:]) != le32(rec) {
		return false
	}
	mpos := int64(int32(le32(rec[24:])))
	if mpos < pos {
		return false
	}
	cig, ok := recordCigar(rec)
	return !ok || mpos < pos+cigarRefLen(cig)
}

// fill decodes the reads of a task and leaves the depth under every rule in
// rules[i].d[:n].
func (m *multiWorker) fill(w *worker, bf *BamFile, t *task) ([]ruleCounts, error) {
	n := int(t.te - t.ts)
	counts := make([]ruleCounts, len(m.rules))
	for i := range m.rules {
		r := &m.rules[i]
		if cap(r.d) < n+1 {
			r.d = make([]int32, n+1)
		}
		r.d = r.d[:n+1]
		clear(r.d)
		r.low.on = false
		if r.starts != nil {
			clear(r.pend)
			clear(r.starts[:])
		}
	}
	if len(t.chunks) == 0 {
		return counts, w.none(t.proof)
	}
	var ops *cigarOps
	quick := uint64(0) // reads that all plain rules count together
	if len(m.plain) > 0 {
		ops = &m.shapes[m.rules[m.plain[0]].shape].ops
		m.common = grow(m.common, n+1)[:n+1]
		clear(m.common)
	}
	w.attach(bf)
	tid, ts, te := int32(t.seg.Tid), t.ts, t.te
	stop, lim := false, t.proof.limit()
	cb := func(rec []byte, voff uint64) bool {
		w.prof.records++
		rt := int32(le32(rec))
		if rt != tid {
			stop = rt > tid || rt < 0
			return !stop
		}
		pos := int64(int32(le32(rec[4:])))
		if pos >= te {
			stop = true
			return false
		}
		flag, mq := le16(rec[14:]), int(rec[9])
		rules := m.all
		if ops != nil && mq != 255 && flag&m.exAll == 0 && flag&m.inAll == m.inAll && mq >= m.qAll && (!m.overlap || !m.near(rec, pos, flag)) {
			nc := int(le16(rec[12:]))
			if co := 32 + int(rec[8]); nc != 2 && co+4*nc <= len(rec) && int32(le32(rec[16:])) >= 0 {
				if e := ops.add(m.common, pos-ts, rec[co:co+4*nc]); e > 0 {
					if t.owns(pos, ts+e) {
						quick++
					}
					if e > lim {
						t.proof.reaches(voff)
					}
				}
				if rules = m.rest; len(rules) == 0 {
					return true
				}
			}
		}
		var cig, qual []byte
		var cs cigStats
		var tags qualTags
		var x int64 // end of the alignment, once a shape is made
		haveCig, haveQual, haveTags, haveKey := false, false, false, false
		for _, i := range rules {
			r := &m.rules[i]
			if flag&r.excl != 0 || flag&r.incl != r.incl || mq < r.minQ {
				continue
			}
			if !haveCig {
				haveCig = true
				var ok bool
				if cig, ok = recordCigar(rec); !ok {
					return true
				}
				for k := range m.shapes {
					m.shapes[k].done = false
				}
			}
			f := r.f
			unknown := false
			if r.needQ {
				if !haveTags {
					haveTags = true
					cs, tags = cigarStats(cig), readQualTags(auxData(rec))
				}
				if f.MinLen > 0 && cs.aln+cs.ins < int64(f.MinLen) || f.Unique && !uniqueTags(&tags) {
					continue
				}
				if f.MinIdent > 0 {
					var fail bool
					if fail, unknown = identityFails(&cs, &tags, f.MinIdent); fail {
						continue
					}
				}
			}
			sh := &m.shapes[r.shape]
			if !sh.done {
				sh.done, sh.bits = true, false
				if sh.bq > 0 && !haveQual {
					haveQual = true
					qual = recQual(rec)
				}
				if sh.bq > 0 && qual != nil {
					if c, ok := setCigar(cig); ok {
						sh.bits = true
						m.qset = wordsFor(m.qset, len(qual))
						qualBits(m.qset, qual, sh.bq, 256)
						sh.set = alignBits(sh.set, cig, c.ref, m.qset, len(qual), sh.del)
						x, sh.end = pos+int64(c.ref), pos+int64(endOfBits(sh.set))
					}
				}
				if !sh.bits {
					q := qual
					if sh.bq == 0 {
						q = nil
					}
					sh.bl, x = appendBlocks(sh.bl[:0], pos, cig, sh.del, q, sh.bq)
					sh.end = spanEnd(sh.bl)
				}
			}
			none := sh.end <= ts || sh.end <= pos
			if none && !(f.OverlapFirst && x > ts) { // else the mate has to know of it
				continue
			}
			if x-ts > lim {
				t.proof.reaches(voff)
			}
			mq255, noQual := r.minQ > 0 && mq == 255, sh.bq > 0 && qual == nil
			dropU, drop255, dropQ := unknown && f.NoIdentDrop, mq255 && f.MapQ255Drop, noQual && f.dropsNoQual(rec)
			drop := dropU || drop255 || dropQ
			if !none && t.owns(pos, sh.end) {
				c := &counts[i]
				if !drop {
					c.Reads++
				}
				// counted whenever every other condition passes, kept or dropped
				if unknown && !drop255 && !dropQ {
					c.NoIdent++
				}
				if mq255 && !dropU && !dropQ {
					c.MapQ255++
				}
				if noQual && !dropU && !drop255 {
					c.NoQual++
				}
			}
			if drop {
				continue
			}
			// the mate, if the pair overlaps and the rule counts that once
			var mate *mateRec
			var first bool
			var mpos int64
			side := flag & (fRead1 | fRead2)
			if f.NoOverlap && flag&fPaired != 0 && flag&(fSecondary|fSupp) == 0 {
				mpos = int64(int32(le32(rec[24:])))
				first = flag&fMateUnmap == 0 && int32(le32(rec[20:])) == rt && mpos >= pos && mpos < x
				if first || r.starts.has(pos) {
					if !haveKey {
						haveKey = true
						m.key = mateKey(m.key[:0], rec, bf.MultiRG)
					}
					if mr, ok := r.pend[string(m.key)]; ok && mr.readEnd != side && mr.mpos == pos && mr.pos == mpos {
						mate, first = &mr, false
						delete(r.pend, string(m.key))
					}
				}
			}
			if sh.bits {
				set := sh.set
				if mate != nil {
					set = append([]uint64(nil), set...) // other rules use it as it is
					mate.removeFrom(set, pos)
				}
				if a, b := max(ts-pos, 0), min(x, te)-pos; a < b {
					addBits(r.low.get(n)[pos+a-ts:], set, int(a), int(b))
				}
				if first {
					mr := mateRec{pos: pos, mpos: mpos, readEnd: side}
					if f.OverlapFirst {
						mr.blocks = []span{{pos, x}}
					} else {
						mr.set = append([]uint64(nil), set...)
					}
					r.pend[string(m.key)] = mr
					r.starts.add(mpos)
				}
				continue
			}
			if sh.bq > 0 { // no base qualities: every base counts
				for _, b := range sh.bl {
					if s, e := max(b.s, ts), min(b.e, te); s < e {
						r.d[s-ts]++
						r.d[e-ts]--
					}
				}
			} else {
				sh.ops.add(r.d, pos-ts, cig)
			}
			if mate != nil {
				for _, a := range mate.spans() {
					for _, b := range sh.bl {
						if s, e := max(a.s, b.s, ts), min(a.e, b.e, te); s < e {
							r.d[s-ts]--
							r.d[e-ts]++
						}
					}
				}
			} else if first {
				r.pend[string(m.key)] = mateRec{blocks: f.forMate(sh.bl, pos, x), pos: pos, mpos: mpos, readEnd: side}
				r.starts.add(mpos)
			}
		}
		return true
	}
	w.rr.share, w.rr.need = t.share, 0
	for i := range m.rules {
		w.rr.need |= m.rules[i].f.cramNeed()
	}
	defer func() { w.rr.need = cnAll }()
	if err := w.rr.read(t.proof, &stop, func(beg, end uint64) error { return w.rr.scan(beg, end, cb) }); err != nil {
		return nil, err
	}
	for _, i := range m.plain {
		counts[i].Reads += quick
		addTo(m.rules[i].d[:n], m.common)
	}
	for i := range m.rules {
		r := &m.rules[i]
		r.low.foldInto(r.d, n, 1)
		cumsum(r.d[:n], r.d[:n], 0)
	}
	return counts, nil
}

// depthSource is a file and the rules to count it with. Regions are given
// in the references of the first source; tid maps them to this file (nil:
// the same).
type depthSource struct {
	bf  *BamFile
	fs  []Filter
	tid map[int]int
}

// depthPiece is a run of consecutive bases inside the union of the regions
// with the depth under every rule (of every source, one after the other).
type depthPiece struct {
	Tid   int
	Start int64
	N     int
	D     [][]int32
}

// multiDepth decodes the regions once and calls work with the per-base
// depths of consecutive pieces of their union, in parallel; consume gets
// the results in genome order.
func multiDepth(ctx context.Context, srcs []depthSource, regions []Region, threads int, prog *Progress,
	work func(p *depthPiece) any, consume func(res any) error) ([]ruleCounts, error) {
	nf := 0
	var files []*BamFile
	for _, s := range srcs {
		files = append(files, s.bf)
		if s.bf.index() == nil {
			return nil, fmt.Errorf("%s: %w", s.bf.Name, errNoIndex)
		}
		nf += len(s.fs)
	}
	threads = max(threads, 1)
	exact := map[int][]Region{}
	for _, r := range mergeRegions(regions) {
		exact[r.Tid] = append(exact[r.Tid], r)
	}
	merged := mergeRegionsGap(regions, regionGap(files...))
	var total int64
	for _, r := range merged {
		total += r.End - r.Start
	}
	lens := limitsFor(files...)
	T := taskSize(total, 1, threads, lens)
	T = max(min(T, 4<<20/int64(max(nf, 1))), 1<<16) // one array per rule
	cut := newCutter(T, 1, total, threads, lens)
	var tasks []*xtask
	var ts [][]*task // per task, per source
	for _, r := range merged {
		first := len(ts)
		for s := r.Start; s < r.End; {
			e := cut.next(s, r.End)
			var row []*task
			for _, src := range srcs {
				tid := r.Tid
				if src.tid != nil {
					tid = src.tid[r.Tid]
				}
				ch := src.bf.index().Query(tid, s, e)
				row = append(row, &task{seg: &Segment{Tid: tid, Start: r.Start}, ts: s, te: e, chunks: ch, cbytes: chunkBytes(ch) + 1, exact: exact[r.Tid]})
			}
			ts = append(ts, row)
			tasks = append(tasks, &xtask{tid: r.Tid, ts: s, te: e, reg: len(ts) - 1})
			s = e
		}
		for i := first + 1; i < len(ts); i++ {
			for k := range srcs {
				a, b := ts[i-1][k], ts[i][k]
				shareWith(&a.share, &b.share, a.chunks, b.chunks)
			}
		}
	}
	for k, src := range srcs {
		col := make([]*task, len(ts))
		for i := range ts {
			col[i] = ts[i][k]
		}
		src.bf.proveTasks(col)
	}
	size := func(row []*task) (n int64) {
		for _, t := range row {
			n += t.cbytes
		}
		return
	}
	if prog != nil {
		var tb int64
		for _, row := range ts {
			tb += size(row)
		}
		prog.addTotal(tb)
	}
	type result struct {
		counts []ruleCounts
		out    []any
	}
	results := make([]*result, len(ts))
	pool := make(chan []*multiWorker, threads)
	for i := 0; i < threads; i++ {
		var ms []*multiWorker
		for _, s := range srcs {
			ms = append(ms, newMultiWorker(s.fs))
		}
		pool <- ms
	}
	counts := make([]ruleCounts, nf)
	ahead := newTasksAhead(len(tasks), func(i int, need func(*BamFile, []Chunk)) {
		for k, s := range srcs {
			need(s.bf, ts[i][k].chunks)
		}
	})
	err := orderedRun(ctx, tasks, threads, srcs[0].bf, ahead, func(w *worker, x *xtask) *taskOut {
		ms := <-pool
		defer func() { pool <- ms }()
		res := &result{}
		var d [][]int32
		for k, s := range srcs {
			c, err := ms[k].fill(w, s.bf, ts[x.reg][k])
			if err != nil {
				return &taskOut{t: x, err: fmt.Errorf("%s: %w", s.bf.Name, err)}
			}
			res.counts = append(res.counts, c...)
			for i := range ms[k].rules {
				d = append(d, ms[k].rules[i].d)
			}
		}
		t := ts[x.reg][0]
		for k := firstRegion(t.exact, t.ts); k < len(t.exact) && t.exact[k].Start < t.te; k++ {
			s, e := max(t.exact[k].Start, t.ts), min(t.exact[k].End, t.te)
			p := &depthPiece{Tid: x.tid, Start: s, N: int(e - s), D: make([][]int32, nf)}
			for i := range d {
				p.D[i] = d[i][s-t.ts : e-t.ts]
			}
			res.out = append(res.out, work(p))
		}
		results[x.reg] = res
		return &taskOut{t: x}
	}, func(r *taskOut) error {
		res := results[r.t.reg]
		results[r.t.reg] = nil
		for k, t := range ts[r.t.reg] {
			var last *proof
			if r.t.reg > 0 {
				last = ts[r.t.reg-1][k].proof
			}
			if err := t.proof.settle(last); err != nil {
				return fmt.Errorf("%s: %w", srcs[k].bf.Name, err)
			}
		}
		for i := range counts {
			counts[i].add(res.counts[i])
		}
		for _, o := range res.out {
			if err := consume(o); err != nil {
				return err
			}
		}
		if prog != nil {
			prog.add(size(ts[r.t.reg]))
		}
		return nil
	})
	return counts, err
}
