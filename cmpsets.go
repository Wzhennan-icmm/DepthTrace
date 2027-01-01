package main

// The quick way of compare to count a record: as sets of positions
// (posbits.go) instead of lists of blocks. It is for records without introns
// and without a mate that may overlap, as long as no evidence is asked for,
// which needs the lists. cmpWorker.run does the others, and what is not
// said here is explained there; the results are the same.

// cmpSets counts such records of a task.
type cmpSets struct {
	ts, te int64
	n      int
	a, b   *Filter
	opsA   cigarOps
	opsB   cigarOps
	// Records eligible under both rules count in base as one of them sees them
	// (asB: rule B, which is the case if only A has a minimum base quality),
	// and in plus and minus where only A or only B counts them.
	asB          bool
	base         posCounts
	plus, minus  posCounts
	onlyA, onlyB posCounts

	// the record in hand, for tally
	pos          int64
	cigarLens    // its lengths
	key          uint64
	kind         int
	all          bool     // A_only, B_only: every position counts
	set          []uint64 // A_only, B_only: the positions that count
	qset, dset   []uint64 // counting: positions that differ, by cause
	hasQ, hasD   bool
	qPlus, dPlus bool // they count under A
	bases        []uint64
	qual         []uint64
}

func (c *cmpSets) begin(ts, te int64, a, b *Filter) {
	c.ts, c.te, c.n, c.a, c.b = ts, te, int(te-ts), a, b
	c.asB = a.MinBaseQ > 0 && b.MinBaseQ <= 0
	c.opsA, c.opsB = cigarOps{}, cigarOps{}
	c.opsA.init(a.CountDel)
	c.opsB.init(b.CountDel)
	for _, x := range [...]*posCounts{&c.base, &c.plus, &c.minus, &c.onlyA, &c.onlyB} {
		x.on = false
	}
}

// finish adds the counts to the difference arrays of the worker.
func (c *cmpSets) finish(cw *cmpWorker) {
	c.base.foldInto(cw.both, c.n, 1)
	c.onlyA.foldInto(cw.dA, c.n, 1)
	c.onlyA.foldInto(cw.dAo, c.n, 1)
	c.onlyB.foldInto(cw.dB, c.n, 1)
	c.onlyB.foldInto(cw.dBo, c.n, 1)
	c.plus.foldInto(cw.dC, c.n, 1)
	c.minus.foldInto(cw.dC, c.n, -1)
	cw.hasC = cw.hasC || c.plus.on || c.minus.on
	if c.asB {
		c.plus.foldInto(cw.dA, c.n, 1)
		c.minus.foldInto(cw.dA, c.n, -1)
	} else {
		c.plus.foldInto(cw.dB, c.n, -1)
		c.minus.foldInto(cw.dB, c.n, 1)
	}
}

// count adds the positions w of the record.
func (c *cmpSets) count(to *posCounts, w []uint64) {
	if a, b := max(c.ts-c.pos, 0), min(int64(c.ref), c.te-c.pos); a < b {
		addBits(to.get(c.n)[c.pos+a-c.ts:], w, int(a), int(b))
	}
}

// positions returns the set of positions that count with a minimum quality of
// q (0: all) and deletions as told.
func (c *cmpSets) positions(cig, qual []byte, q int, del bool) []uint64 {
	if q <= 0 {
		return alignBits(c.set, cig, c.ref, nil, 0, del)
	}
	c.qual = wordsFor(c.qual, len(qual))
	qualBits(c.qual, qual, q, 256)
	return alignBits(c.set, cig, c.ref, c.qual, len(qual), del)
}

// add counts a record that is eligible under one rule or both. It returns
// whether the record has something to tally.
func (c *cmpSets) add(cw *cmpWorker, cig, qual []byte, passA, passB bool, maskA, maskB uint32) bool {
	qa, qb := c.a.MinBaseQ, c.b.MinBaseQ
	if qual == nil {
		qa, qb = 0, 0
	}
	x := c.pos - c.ts
	if passA != passB {
		f, ops, d, only, q := c.a, &c.opsA, [2][]int32{cw.dA, cw.dAo}, &c.onlyA, qa
		c.kind, c.key = kindAOnly, kindAOnly<<32|uint64(maskB)
		if passB {
			f, ops, d, only, q = c.b, &c.opsB, [2][]int32{cw.dB, cw.dBo}, &c.onlyB, qb
			c.kind, c.key = kindBOnly, kindBOnly<<32|uint64(maskA)
			cw.hasBo = true
		} else {
			cw.hasAo = true
		}
		c.all = q <= 0 && (f.CountDel || c.del == 0)
		if !c.all {
			c.set = c.positions(cig, qual, q, f.CountDel)
		}
		if q <= 0 {
			ops.add(d[0], x, cig)
			ops.add(d[1], x, cig)
		} else {
			c.count(only, c.set)
		}
		return true
	}
	switch {
	case c.asB:
		c.opsB.add(cw.both, x, cig)
	case qa <= 0:
		c.opsA.add(cw.both, x, cig)
	default:
		c.set = c.positions(cig, qual, qa, c.a.CountDel)
		c.count(&c.base, c.set)
	}
	c.kind = kindCounting
	c.hasQ = qa != qb
	c.hasD = c.a.CountDel != c.b.CountDel && c.del > 0
	if c.hasQ {
		c.qPlus = qa < qb
		c.qual = wordsFor(c.qual, len(qual))
		qualBits(c.qual, qual, max(min(qa, qb), 0), max(qa, qb))
		c.qset = alignBits(c.qset, cig, c.ref, c.qual, len(qual), false)
		c.count(c.side(c.qPlus), c.qset)
	}
	if c.hasD {
		c.dPlus = c.a.CountDel
		c.dset = delBits(c.dset, cig, c.ref)
		c.count(c.side(c.dPlus), c.dset)
	}
	return c.hasQ || c.hasD
}

func (c *cmpSets) side(plus bool) *posCounts {
	if plus {
		return &c.plus
	}
	return &c.minus
}

// tally adds the record added last to the reasons of an interval or region.
func (c *cmpSets) tally(iv *cmpInterval, t *reasonStore) {
	a, b := int(max(iv.Start-c.pos, 0)), int(min(iv.End-c.pos, int64(c.ref)))
	if a >= b {
		return
	}
	if n, q, d := c.countIn(a, b); n+q+d != 0 {
		c.book(n, q, d, t.of(iv))
	}
}

// tallyIn adds the record once for all the sorted, disjoint regions together.
func (c *cmpSets) tallyIn(regs []Region, to *ivReasons) {
	var n, q, d int64
	for k := firstRegion(regs, c.pos); k < len(regs) && regs[k].Start < c.pos+int64(c.ref); k++ {
		x, y, z := c.countIn(int(max(regs[k].Start-c.pos, 0)), int(min(regs[k].End-c.pos, int64(c.ref))))
		n, q, d = n+x, q+y, d+z
	}
	if n+q+d != 0 {
		c.book(n, q, d, to)
	}
}

// countIn counts the positions [a, b) of the record that count under one
// rule only: of an A_only or B_only record, or by cause.
func (c *cmpSets) countIn(a, b int) (n, q, d int64) {
	switch {
	case c.kind != kindCounting && c.all:
		n = int64(b - a)
	case c.kind != kindCounting:
		n = int64(countBits(c.set, a, b))
	default:
		if c.hasQ {
			q = int64(countBits(c.qset, a, b))
		}
		if c.hasD {
			d = int64(countBits(c.dset, a, b))
		}
	}
	return
}

func (c *cmpSets) book(n, q, d int64, to *ivReasons) {
	switch c.kind {
	case kindAOnly:
		to.add(c.key, n, n, 0)
		return
	case kindBOnly:
		to.add(c.key, n, 0, n)
		return
	}
	var plus, minus int64
	mask := uint64(0)
	part := func(n int64, isPlus bool, cause uint64) {
		if n == 0 {
			return
		}
		mask |= cause
		if isPlus {
			plus += n
			to.add(kindCause<<32|cause, n, n, 0)
		} else {
			minus += n
			to.add(kindCause<<32|cause, -n, 0, n)
		}
	}
	part(q, c.qPlus, cntQuality)
	part(d, c.dPlus, cntDeletion)
	to.add(kindCounting<<32|mask, plus-minus, plus, minus)
}

// delBits makes w the set of the deleted positions of an alignment.
func delBits(w []uint64, cig []byte, ref int) []uint64 {
	w = wordsFor(w, ref)
	clear(w)
	x := 0
	for ; len(cig) >= 4; cig = cig[4:] {
		v := le32(cig)
		l := int(v >> 4)
		switch v & 15 {
		case cDel:
			setBits(w, x, x+l)
			x += l
		case cMatch, cEqual, cDiff, cRefSkip:
			x += l
		}
	}
	return w
}

// lastCounted returns the end of the last position that an alignment without
// introns counts, or -1 if there is none. end is the end of the alignment.
func lastCounted(cig, qual []byte, end int64, query, minQ int, del bool) int64 {
	i := query
	for k := len(cig) - 4; k >= 0; k -= 4 {
		v := le32(cig[k:])
		l := int(v >> 4)
		if l == 0 {
			continue
		}
		switch v & 15 {
		case cMatch, cEqual, cDiff:
			if qual == nil || minQ <= 0 {
				return end
			}
			for j := i - 1; j >= i-l; j-- {
				if int(qual[j]) >= minQ {
					return end - int64(i-1-j)
				}
			}
			end -= int64(l)
			i -= l
		case cDel:
			if del {
				return end
			}
			end -= int64(l)
		case cIns, cSoft:
			i -= l
		}
	}
	return -1
}

// ---------------------------------------------------------------------------

// reasonStore holds the reason maps of the intervals or regions that a task
// meets.
type reasonStore struct {
	all  map[*cmpInterval]*ivReasons
	near [64]*ivReasons // the ones used last, by interval
}

func (t *reasonStore) reset() {
	t.all = map[*cmpInterval]*ivReasons{}
	t.near = [64]*ivReasons{}
}

// of returns the table of an interval.
func (t *reasonStore) of(iv *cmpInterval) *ivReasons {
	if r := t.near[iv.ID&63]; r != nil && r.iv == iv {
		return r
	}
	r := t.all[iv]
	if r == nil {
		r = &ivReasons{iv: iv, m: map[uint64]*reasonAcc{}}
		t.all[iv] = r
	}
	t.near[iv.ID&63] = r
	return r
}

type ivReasons struct {
	iv   *cmpInterval
	m    map[uint64]*reasonAcc
	near [8]struct { // the keys used last
		key uint64
		acc *reasonAcc
	}
}

// add adds one record to a key.
func (t *ivReasons) add(key uint64, bases, plus, minus int64) {
	c := &t.near[(key>>32*3+key)&7]
	a := c.acc
	if a == nil || c.key != key {
		if a = t.m[key]; a == nil {
			a = &reasonAcc{}
			t.m[key] = a
		}
		c.key, c.acc = key, a
	}
	a.records++
	a.bases += bases
	a.plus += plus
	a.minus += minus
}
