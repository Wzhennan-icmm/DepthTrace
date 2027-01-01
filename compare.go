package main

// compare: exact comparison of two counting policies on the same regions,
// decoding each BGZF block once. For every base x, Δ(x) = D_A(x) − D_B(x).
//
// A record's contribution under a policy, c_P, is the set of reference
// positions it adds to D_P: nothing if the record is not eligible under P;
// otherwise its counted blocks (M/=/X bases with quality ≥ the policy's
// base-quality threshold, plus CIGAR D when the policy counts deletions)
// minus the overlap with its mate when P counts mate overlaps once. The
// overlap is taken off the mate met second in file order (the later
// start; for equal starts, the later record): the first mate keeps its
// bases, and only when it is eligible under P and has counted bases there.
//
// Every record whose contribution differs inside the compared regions is
// in exactly one class, in this fixed order:
//
//  1. A only: eligible under A but not B, keyed by the exclusive
//     combination of B's failing conditions ("mapq+supplementary");
//  2. B only: eligible under B but not A, keyed by A's conditions;
//  3. counting: eligible under both, c_A ≠ c_B. Each differing position is
//     attributed to one cause: if the record's own counted blocks differ
//     there, count_deletions (a CIGAR D position) or base_quality (an
//     M/=/X position); otherwise the subtracted mate overlap differs there:
//     mate_overlap when only one policy counts overlaps once, mate_transfer
//     when both do but the overlap moved (the mate is eligible, or counts
//     the position, under one policy only: its bases pass to this record).
//
// Δ = A_only − B_only + counting, exactly, at every base and in every
// interval; for each record plus = |c_A ∖ c_B|, minus = |c_B ∖ c_A| and
// net = plus − minus. Quantiles, coverage and maxima are computed from D_A
// and D_B independently, never from the parts.

import (
	"context"
	"crypto/sha256"
	"encoding/binary"
	"encoding/hex"
	"fmt"
	"hash"
	"io"
	"math"
	"os"
	"path/filepath"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

// Exclusion conditions of a policy (bits of a reason mask).
const (
	rUnmapped = 1 << iota
	rSecondary
	rSupplementary
	rDuplicate
	rQCFail
	rFlagOther
	rFlagMissing
	rMapQ
	rMapQ255
	rMultimap
	rIdentity
	rIdentityUnknown
	rShort
	rBaseQualUnknown
	nReasons = iota
)

var reasonNames = [nReasons]string{"unmapped", "secondary", "supplementary", "duplicate", "qcfail", "flag_other",
	"flag_missing", "mapq", "mapq255", "multimap", "identity", "identity_unknown", "short", "base_quality_unknown"}

// Causes of counting differences (records eligible under both policies).
const (
	cntDeletion = 1 << iota // CIGAR D counted under one policy only
	cntQuality              // M/=/X base above one policy's base-quality threshold only
	cntOverlap              // mate overlap counted once under one policy only
	cntTransfer             // both count overlaps once; the overlap moved between the mates
	nCauses     = iota
)

var causeNames = [nCauses]string{"count_deletions", "base_quality", "mate_overlap", "mate_transfer"}

func causeString(m uint32) string {
	if m == 0 {
		return "-"
	}
	var parts []string
	for i := 0; i < nCauses; i++ {
		if m&(1<<i) != 0 {
			parts = append(parts, causeNames[i])
		}
	}
	return strings.Join(parts, "+")
}

// keyName names a reason key: failing conditions, or counting causes.
func keyName(kind int, mask uint32) string {
	if kind == kindCounting || kind == kindCause {
		return causeString(mask)
	}
	return reasonString(mask)
}

func reasonString(m uint32) string {
	if m == 0 {
		return "-"
	}
	var parts []string
	for i := 0; i < nReasons; i++ {
		if m&(1<<i) != 0 {
			parts = append(parts, reasonNames[i])
		}
	}
	return strings.Join(parts, "+")
}

// recordEval holds what a policy decided about one record.
type recordEval struct {
	mask    uint32 // failing conditions (0 = eligible)
	unknown bool   // identity could not be determined (MinIdent set)
	mq255   bool   // MAPQ 255 while a MAPQ threshold applies
	noQual  bool   // no base qualities while MinBaseQ is set
}

// cmpRead is what compare looks at in an alignment. In the viewer it can come
// from a summary tile instead of the BAM; then rec is nil, and q and p say
// what filters and mate overlaps need to know.
type cmpRead struct {
	pos   int64
	flag  uint16
	mapq  uint8
	owner bool // counted as a read, and attributed, by this task
	cig   []byte
	rec   []byte
	voff  uint64
	q     *tileQual
	p     *tilePair
}

// mate tells where the mate of a pair starts, and whether that is not before
// this one, but before end, which is where this one ends.
func (a *cmpRead) mate(end int64) (mpos int64, inside bool) {
	if a.p != nil {
		return int64(a.p.mpos), a.p.first
	}
	mpos = int64(int32(le32(a.rec[24:])))
	return mpos, a.flag&fMateUnmap == 0 && le32(a.rec[20:]) == le32(a.rec) && mpos >= a.pos && mpos < end
}

// evalPolicy evaluates every condition of f (no short cut), so that the
// mask is the complete combination of reasons. Eligible iff mask == 0,
// which is exactly the decision of worker.fill.
func evalPolicy(a *cmpRead, f *Filter) recordEval {
	var ev recordEval
	excl, incl, minQ := f.flagsAndMapQ()
	hit := a.flag & excl
	if hit&fUnmapped != 0 {
		ev.mask |= rUnmapped
	}
	if hit&fSecondary != 0 {
		ev.mask |= rSecondary
	}
	if hit&fSupp != 0 {
		ev.mask |= rSupplementary
	}
	if hit&fDup != 0 {
		ev.mask |= rDuplicate
	}
	if hit&fQCFail != 0 {
		ev.mask |= rQCFail
	}
	if hit&^(fUnmapped|fSecondary|fSupp|fDup|fQCFail) != 0 {
		ev.mask |= rFlagOther
	}
	if a.flag&incl != incl {
		ev.mask |= rFlagMissing
	}
	mq := int(a.mapq)
	if mq < minQ {
		ev.mask |= rMapQ
	}
	if minQ > 0 && mq == 255 {
		ev.mq255 = true
		if f.MapQ255Drop {
			ev.mask |= rMapQ255
		}
	}
	if f.needQual() {
		var short, multi, fail, unknown bool
		if a.rec == nil {
			short = int64(a.q.alen) < int64(f.MinLen)
			multi = f.Unique && !a.q.unique
			if f.MinIdent > 0 {
				fail, unknown = a.q.identityFails(f.MinIdent)
			}
		} else {
			cs := cigarStats(a.cig)
			short = cs.aln+cs.ins < int64(f.MinLen)
			if f.Unique || f.MinIdent > 0 {
				q := readQualTags(auxData(a.rec))
				multi = f.Unique && !uniqueTags(&q)
				if f.MinIdent > 0 {
					fail, unknown = identityFails(&cs, &q, f.MinIdent)
				}
			}
		}
		if f.MinLen > 0 && short {
			ev.mask |= rShort
		}
		if multi {
			ev.mask |= rMultimap
		}
		if unknown {
			ev.unknown = true
			if f.NoIdentDrop {
				ev.mask |= rIdentityUnknown
			}
		} else if fail {
			ev.mask |= rIdentity
		}
	}
	if f.MinBaseQ > 0 && recQual(a.rec) == nil {
		ev.noQual = true
		if f.dropsNoQual(a.rec) {
			ev.mask |= rBaseQualUnknown
		}
	}
	return ev
}

// refBlocks appends the reference blocks a record covers under a policy.
// Operations of no length, which some programs write, make no block.
func refBlocks(dst []span, pos int64, cig []byte, countDel bool) ([]span, int64) {
	x := pos
	for i := 0; i+4 <= len(cig); i += 4 {
		cv := le32(cig[i:])
		l := int64(cv >> 4)
		if l == 0 {
			continue
		}
		switch cv & 15 {
		case cMatch, cEqual, cDiff:
		case cDel:
			if !countDel {
				x += l
				continue
			}
		case cRefSkip:
			x += l
			continue
		default:
			continue
		}
		if k := len(dst) - 1; k >= 0 && dst[k].e == x {
			dst[k].e = x + l
		} else {
			dst = append(dst, span{x, x + l})
		}
		x += l
	}
	return dst, x
}

// overlapSpans appends the intersections of two sorted block lists.
func overlapSpans(dst, a, b []span) []span {
	for _, x := range a {
		for _, y := range b {
			if s, e := max(x.s, y.s), min(x.e, y.e); s < e {
				dst = append(dst, span{s, e})
			}
		}
	}
	return dst
}

// spanEnd is the end of the last span, or -1.
func spanEnd(sp []span) int64 {
	if len(sp) == 0 {
		return -1
	}
	return sp[len(sp)-1].e
}

// spanSub appends a ∖ b to dst (a and b sorted and disjoint).
func spanSub(dst, a, b []span) []span {
	j := 0
	for _, x := range a {
		cur := x
		for j < len(b) && b[j].e <= cur.s {
			j++
		}
		for k := j; k < len(b) && b[k].s < cur.e; k++ {
			if b[k].s > cur.s {
				dst = append(dst, span{cur.s, b[k].s})
			}
			cur.s = max(cur.s, b[k].e)
			if cur.s >= cur.e {
				break
			}
		}
		if cur.s < cur.e {
			dst = append(dst, cur)
		}
	}
	return dst
}

// spanAnd appends a ∩ b to dst (a and b sorted and disjoint).
func spanAnd(dst, a, b []span) []span {
	i, j := 0, 0
	for i < len(a) && j < len(b) {
		if s, e := max(a[i].s, b[j].s), min(a[i].e, b[j].e); s < e {
			dst = append(dst, span{s, e})
		}
		if a[i].e < b[j].e {
			i++
		} else {
			j++
		}
	}
	return dst
}

// delSpans appends the reference spans of a record's CIGAR D operations.
func delSpans(dst []span, pos int64, cig []byte) []span {
	x := pos
	for i := 0; i+4 <= len(cig); i += 4 {
		cv := le32(cig[i:])
		l := int64(cv >> 4)
		switch cv & 15 {
		case cDel:
			dst = append(dst, span{x, x + l})
			x += l
		case cMatch, cEqual, cDiff, cRefSkip:
			x += l
		}
	}
	return dst
}

// firstRegion is the index of the first of the sorted, disjoint regions
// that ends after x.
func firstRegion(regs []Region, x int64) int {
	return sort.Search(len(regs), func(i int) bool { return regs[i].End > x })
}

// spansMeet reports whether any span overlaps the sorted, disjoint regions.
func spansMeet(sp []span, regs []Region) bool {
	for _, x := range sp {
		if k := firstRegion(regs, x.s); k < len(regs) && regs[k].Start < x.e {
			return true
		}
	}
	return false
}

// meets reports whether [s, e) overlaps the sorted, disjoint regions. The
// input-identity digest and the read counts of a comparison both use it on
// the exact union of the compared regions, never on the wider ranges that
// are read together.
func meets(regs []Region, s, e int64) bool {
	k := firstRegion(regs, s)
	return k < len(regs) && regs[k].Start < e
}

// clipTo appends the parts of the spans inside the sorted, disjoint regions.
func clipTo(dst, sp []span, regs []Region) []span {
	for _, x := range sp {
		for k := firstRegion(regs, x.s); k < len(regs) && regs[k].Start < x.e; k++ {
			if s, e := max(x.s, regs[k].Start), min(x.e, regs[k].End); s < e {
				dst = append(dst, span{s, e})
			}
		}
	}
	return dst
}

func totalLen(sp []span) int64 {
	var n int64
	for _, x := range sp {
		n += x.e - x.s
	}
	return n
}

// countingParts splits c_A ∖ c_B (plus) and c_B ∖ c_A (minus) of a record
// eligible under both policies by cause into cw.parts: where the record's
// own counted blocks differ, count_deletions (D positions) or base_quality
// (M/=/X positions); elsewhere the subtracted mate overlap differs
// (ovCause). The parts are disjoint and add up to c_A − c_B.
func (cw *cmpWorker) countingParts(pos int64, cig []byte, delDiff, qualDiff bool, ovCause uint32) {
	sp := &cw.sp
	sp[0] = spanSub(sp[0][:0], cw.blA, cw.blB)
	sp[1] = spanSub(sp[1][:0], sp[0], cw.ovA) // plus, own blocks
	sp[2] = spanSub(sp[2][:0], cw.blB, cw.blA)
	sp[3] = spanSub(sp[3][:0], sp[2], cw.ovB) // minus, own blocks
	sp[4] = spanAnd(sp[4][:0], cw.blA, cw.ovB)
	sp[5] = spanSub(sp[5][:0], sp[4], cw.ovA) // plus, overlap (ovB ⊆ blB)
	sp[6] = spanAnd(sp[6][:0], cw.blB, cw.ovA)
	sp[7] = spanSub(sp[7][:0], sp[6], cw.ovB) // minus, overlap
	cw.parts = cw.parts[:0]
	put := func(s []span, sign int64, cause uint32) {
		if len(s) > 0 {
			cw.parts = append(cw.parts, attrPart{s, sign, cause})
		}
	}
	switch {
	case delDiff && qualDiff:
		sp[8] = delSpans(sp[8][:0], pos, cig)
		sp[9] = spanAnd(sp[9][:0], sp[1], sp[8])
		sp[10] = spanSub(sp[10][:0], sp[1], sp[8])
		sp[11] = spanAnd(sp[11][:0], sp[3], sp[8])
		sp[12] = spanSub(sp[12][:0], sp[3], sp[8])
		put(sp[9], 1, cntDeletion)
		put(sp[10], 1, cntQuality)
		put(sp[11], -1, cntDeletion)
		put(sp[12], -1, cntQuality)
	case delDiff:
		put(sp[1], 1, cntDeletion)
		put(sp[3], -1, cntDeletion)
	default:
		put(sp[1], 1, cntQuality)
		put(sp[3], -1, cntQuality)
	}
	put(sp[5], 1, ovCause)
	put(sp[7], -1, ovCause)
}

// lenIn is the total length of spans inside the sorted, disjoint regions.
func lenIn(sp []span, regs []Region) int64 {
	var n int64
	for _, x := range sp {
		for k := firstRegion(regs, x.s); k < len(regs) && regs[k].Start < x.e; k++ {
			n += min(x.e, regs[k].End) - max(x.s, regs[k].Start)
		}
	}
	return n
}

// clippedLen is the total length of spans inside [s, e).
func clippedLen(sp []span, s, e int64) int64 {
	var n int64
	for _, x := range sp {
		if a, b := max(x.s, s), min(x.e, e); a < b {
			n += b - a
		}
	}
	return n
}

// ---------------------------------------------------------------------------
// Intervals: the regions (or windows inside them) that are summarised.

type cmpInterval struct {
	ID         int
	Name       string
	Region     int // 1-based index of the region it belongs to
	Tid        int
	Start, End int64

	sumA, sumB   uint64
	covA, covB   int64
	maxA, maxB   uint32
	lost, gained []int64 // per threshold: D_A >= T > D_B, and D_B >= T > D_A
	aOnly, bOnly int64   // read-bases
	hA, hB       []hiCount
	reasons      map[uint64]*reasonAcc
}

// reasonAcc accumulates the records of one reason key inside one interval
// or region: bases is their read-bases (A_only, B_only: the contribution
// under the policy that counts them; counting: plus − minus), plus and
// minus the read-bases counted under A only and under B only.
type reasonAcc struct {
	records     int64
	bases       int64
	plus, minus int64
}

func (x *reasonAcc) add(a *reasonAcc) {
	x.records += a.records
	x.bases += a.bases
	x.plus += a.plus
	x.minus += a.minus
}

// reason keys: kind << 32 | mask. kindCause keys (one cause each) hold the
// per-cause totals of counting records; a record with several causes is
// in several of them, but their bases add up (each position has one cause).
const (
	kindAOnly    = 1
	kindBOnly    = 2
	kindCounting = 3
	kindCause    = 4
)

// causeBases is the net read-bases of one counting cause in a reason map.
func causeBases(m map[uint64]*reasonAcc, c uint32) int64 {
	if x := m[uint64(kindCause)<<32|uint64(c)]; x != nil {
		return x.bases
	}
	return 0
}

type intervalIndex struct {
	byTid  map[int][]*cmpInterval // sorted by start
	maxEnd map[int][]int64        // prefix maximum of end
}

func newIntervalIndex(ivs []*cmpInterval) *intervalIndex {
	ix := &intervalIndex{byTid: map[int][]*cmpInterval{}, maxEnd: map[int][]int64{}}
	for _, iv := range ivs {
		ix.byTid[iv.Tid] = append(ix.byTid[iv.Tid], iv)
	}
	for t, l := range ix.byTid {
		sort.SliceStable(l, func(i, j int) bool { return l[i].Start < l[j].Start })
		me := make([]int64, len(l))
		var m int64
		for i, iv := range l {
			m = max(m, iv.End)
			me[i] = m
		}
		ix.maxEnd[t] = me
	}
	return ix
}

// each calls fn for every interval of tid overlapping [s, e).
func (ix *intervalIndex) each(tid int, s, e int64, fn func(*cmpInterval)) {
	l := ix.byTid[tid]
	me := ix.maxEnd[tid]
	hi := sort.Search(len(l), func(i int) bool { return l[i].Start >= e })
	for j := hi - 1; j >= 0 && me[j] > s; j-- {
		if l[j].End > s {
			fn(l[j])
		}
	}
}

// ---------------------------------------------------------------------------

// mergedOn lists the merged regions of every reference (evidence clipping).
type mergedSet map[int][]Region

type CompareOpts struct {
	File       *BamFile
	Regions    []Region // as given (names kept); intervals unless Window > 0
	Window     int64    // > 0: intervals are windows of this size inside each region
	A, B       Filter
	NameA      string
	NameB      string
	Thresholds []int
	Threads    int
	Tracks     string // all | delta | none
	OutDir     string
	Gzip       string // auto | yes | no
	Evidence   bool   // write evidence.tsv(.gz) for all differing records
	EvidOut    io.Writer
	EvidLimit  int // > 0: keep at most this many evidence rows in memory (viewer preview)
	Prog       *Progress
	// RecordDigest: digest every record whose reference span meets the
	// regions, in file order (input identity independent of the BGZF layout)
	RecordDigest bool
	recHash      hash.Hash
	// CheckLE: B may only lose reads (sensitivity analysis); every position
	// where D_B > D_A is counted in ExceedN and the first one kept in Exceed
	CheckLE bool
	// FlipOut receives the runs of constant threshold state of threshold k
	// (index into Thresholds) in genome order, over the union of the regions;
	// with FlipAll false only the runs whose state changes
	FlipOut func(k int, r *flipRun) error
	FlipAll bool

	merged  mergedSet // regions merged across gaps < 64 kb: the tasks
	exact   mergedSet // the union of the regions: what is compared
	regx    *intervalIndex
	overlap bool // some intervals overlap: the union is summed on its own

	// results
	RegionReasons []map[uint64]*reasonAcc // per region: records counted once per region
	Reads         [2]int64                // eligible reads under A and B (counted once)
	Union         cmpTotals               // every compared base once (regions may overlap or repeat)
	Rows          cmpTotals               // the sum over the intervals, as given
	ExceedN       int64                   // with CheckLE: positions where D_B > D_A
	Exceed        *exceedAt               // the first of them
	Intervals     []*cmpInterval
	Evid          []string // rows, up to EvidLimit
	EvidTotal     int64
	Undet         [2]struct{ identity, mapq255, qual int64 } // A, B: undeterminable attributes of reads
	Outputs       []string
	RecCount      int64  // with RecordDigest: records digested
	RecSHA256     string // with RecordDigest: SHA-256 over their SHA-256s
}

// exceedAt is a position where B is deeper than A although B only drops reads.
type exceedAt struct {
	Tid  int
	Pos  int64 // 0-based
	A, B int32
}

// cmpTotals are sums over a set of bases. Length is the denominator of the
// means and percentages: over the intervals as given (a base in two
// intervals counts twice) or over their union (every base once).
type cmpTotals struct {
	N            int // intervals, or merged regions
	Length       int64
	SumA, SumB   uint64
	CovA, CovB   int64
	AOnly, BOnly int64
	Lost, Gained []int64
	Reasons      map[uint64]*reasonAcc // nil for the sum over intervals
	Cnt          [nCauses]int64        // counting part by cause, net
	Plus, Minus  int64                 // positions counted under A only, under B only
}

func (t *cmpTotals) counting() int64 { return t.Cnt[0] + t.Cnt[1] + t.Cnt[2] + t.Cnt[3] }

// addReasons books the counting part and the gross contributions of a
// reason map.
func (t *cmpTotals) addReasons(m map[uint64]*reasonAcc) {
	for c := range t.Cnt {
		t.Cnt[c] += causeBases(m, 1<<c)
	}
	for k, a := range m {
		if kind := int(k >> 32); kind == kindAOnly || kind == kindBOnly || kind == kindCounting {
			t.Plus += a.plus
			t.Minus += a.minus
		}
	}
}

func (t *cmpTotals) addInterval(iv *cmpInterval) {
	t.N++
	t.Length += iv.End - iv.Start
	t.SumA += iv.sumA
	t.SumB += iv.sumB
	t.CovA += iv.covA
	t.CovB += iv.covB
	t.AOnly += iv.aOnly
	t.BOnly += iv.bOnly
	for k := range t.Lost {
		t.Lost[k] += iv.lost[k]
		t.Gained[k] += iv.gained[k]
	}
	t.addReasons(iv.reasons)
}

// cmpTask is a piece of a merged region.
type cmpTask struct {
	tid     int
	ts, te  int64
	first   bool  // first task of its merged region
	prevEnd int64 // end of the previous merged region on this reference (-1 if none)
	regS    int64 // merged region bounds (evidence segments are clipped to them)
	regE    int64
	chunks  []Chunk
	share   []cacheRange
	cbytes  int64
	tiles   []*tile // instead of the chunks
	proof   *proof
	bulk    bool // see recordReader.bulk
}

type cmpOut struct {
	t        *cmpTask
	err      error
	tracks   [6]trackPart // A, B, delta, A only, B only, counting
	parts    []ivPart
	reason   map[*cmpInterval]*ivReasons
	regRsn   map[*cmpInterval]*ivReasons
	reads    [2]int64
	evidText []byte   // rows for EvidOut
	evid     []string // rows, up to EvidLimit
	evidN    int64
	undet    [2][3]int64 // identity, MAPQ 255, base qualities
	recSum   []byte      // SHA-256 of each owned record in the regions (RecordDigest)
	recN     int64
	union    []ivPart    // parts of the union of overlapping regions
	uniRsn   *ivReasons  // with several regions: differing records, once each
	flips    [][]flipRun // per threshold
	excN     int64       // CheckLE
	exc      *exceedAt
}

// ivPart is one interval's share of a task.
type ivPart struct {
	iv           *cmpInterval
	sumA, sumB   uint64
	covA, covB   int64
	minA, minB   uint32
	maxA, maxB   uint32
	lost, gained []int64
	aOnly, bOnly int64
	hA, hB       []hiCount
}

type cmpWorker struct {
	w                *worker
	dA, dB, dAo, dBo []int32
	dC, delta        []int32
	hasAo, hasBo     bool // dAo, dBo, dC hold something else than zeros
	hasC             bool
	both             []int32 // of records that count the same under A and B
	starts           mateStarts
	op               [1]uint32
	pendA, pendB     map[string]mateRec
	blA, blB         []span
	ovA, ovB         []span
	cA, cB           []span // contributions: blocks minus subtracted overlap
	sp               [13]span3
	parts            []attrPart
	clip             [3][]span // see evidence
	track            trackText
	sets             cmpSets
	ivT, rgT         reasonStore // of intervals, of regions
	mateV            uint64      // virtual offset of the mate whose overlap was subtracted
	hasMate          bool
	key              []byte
	vals             []uint32
	pairs            []hiCount
	rgSample         map[string]string
	evidBuf          []byte
	opts             *CompareOpts
}

type span3 = []span

// attrPart is a piece of a differing record's contribution: positions
// counted under A only (sign +1) or under B only (sign -1), with their
// counting cause (0 for A_only and B_only records).
type attrPart struct {
	sp    []span
	sign  int64
	cause uint32
}

var trackNames = [6]string{"A", "B", "delta", "A_only", "B_only", "counting"}

func (o *CompareOpts) needCounting() bool {
	return o.A.CountDel != o.B.CountDel || o.A.MinBaseQ != o.B.MinBaseQ || o.A.NoOverlap || o.B.NoOverlap
}

// Compare runs the comparison and writes the outputs into o.OutDir (if set).
func Compare(ctx context.Context, o *CompareOpts) error {
	bf := o.File
	if bf.index() == nil {
		return errNoIndex
	}
	if o.Threads < 1 {
		o.Threads = 1
	}
	if len(o.Thresholds) == 0 {
		o.Thresholds = []int{10}
	}
	o.recHash, o.RecCount, o.RecSHA256 = nil, 0, ""
	if o.RecordDigest {
		o.recHash = sha256.New()
		defer func() { o.RecSHA256 = hex.EncodeToString(o.recHash.Sum(nil)) }()
	}
	// intervals
	o.Intervals = nil
	for ri, r := range o.Regions {
		if o.Window > 0 {
			for x := r.Start; x < r.End; {
				e := min((x/o.Window+1)*o.Window, r.End)
				o.Intervals = append(o.Intervals, &cmpInterval{ID: len(o.Intervals) + 1, Name: r.Name, Region: ri + 1, Tid: r.Tid, Start: x, End: e})
				x = e
			}
		} else {
			o.Intervals = append(o.Intervals, &cmpInterval{ID: len(o.Intervals) + 1, Name: r.Name, Region: ri + 1, Tid: r.Tid, Start: r.Start, End: r.End})
		}
	}
	nT := len(o.Thresholds)
	for _, iv := range o.Intervals {
		iv.lost, iv.gained = make([]int64, nT), make([]int64, nT)
		iv.reasons = map[uint64]*reasonAcc{}
	}
	ivx := newIntervalIndex(o.Intervals)
	regIv := make([]*cmpInterval, len(o.Regions))
	for ri, r := range o.Regions {
		regIv[ri] = &cmpInterval{ID: ri, Tid: r.Tid, Start: r.Start, End: r.End}
	}
	o.regx = newIntervalIndex(regIv)
	o.RegionReasons = make([]map[uint64]*reasonAcc, len(o.Regions))
	for i := range o.RegionReasons {
		o.RegionReasons[i] = map[uint64]*reasonAcc{}
	}
	// tasks over merged regions (nearby regions share their blocks)
	merged := mergeRegionsGap(o.Regions, regionGap(o.File))
	o.merged, o.exact = mergedSet{}, mergedSet{}
	for _, r := range merged {
		o.merged[r.Tid] = append(o.merged[r.Tid], r)
	}
	nT = len(o.Thresholds)
	o.Union = cmpTotals{Lost: make([]int64, nT), Gained: make([]int64, nT), Reasons: map[uint64]*reasonAcc{}}
	o.Rows = cmpTotals{Lost: make([]int64, nT), Gained: make([]int64, nT)}
	o.ExceedN, o.Exceed = 0, nil
	for _, r := range mergeRegionsGap(o.Regions, 0) {
		o.exact[r.Tid] = append(o.exact[r.Tid], r)
		o.Union.N++
		o.Union.Length += r.End - r.Start
	}
	var given int64
	for _, r := range o.Regions {
		given += r.End - r.Start
	}
	o.overlap = given != o.Union.Length
	var total int64
	for _, r := range merged {
		total += r.End - r.Start
	}
	lens := limitsFor(bf)
	T := taskSize(total, max(o.Window, 1), o.Threads, lens)
	T = min(T, max(256<<10, lens.least)) // per-base buffers: 7 arrays per task, best in the L2 cache
	if o.Window > 0 && o.Window <= maxAlignedBin {
		T = max(T/o.Window, 1) * o.Window
	}
	cut := newCutter(T, o.Window, total, o.Threads, lens)
	ix := bf.index()
	var tasks []*cmpTask
	prevEnd := map[int]int64{}
	for _, r := range merged {
		pe, ok := prevEnd[r.Tid]
		if !ok {
			pe = -1
		}
		first := len(tasks)
		for ts := r.Start; ts < r.End; {
			te := cut.next(ts, r.End)
			ch := ix.Query(r.Tid, ts, te)
			tasks = append(tasks, &cmpTask{tid: r.Tid, ts: ts, te: te, first: ts == r.Start, prevEnd: pe, regS: r.Start, regE: r.End,
				chunks: ch, cbytes: chunkBytes(ch) + 1})
			ts = te
		}
		for i := first + 1; i < len(tasks); i++ {
			shareWith(&tasks[i-1].share, &tasks[i].share, tasks[i-1].chunks, tasks[i].chunks)
		}
		prevEnd[r.Tid] = r.End
	}
	proofs := make([]*proof, len(tasks))
	for i, t := range tasks {
		t.proof = &proof{tid: int32(t.tid), ts: t.ts, te: t.te, chunks: t.chunks}
		proofs[i] = t.proof
	}
	bf.prove(proofs)
	// in the viewer, from summary tiles where they tell enough
	if tiles != nil && !o.Evidence && o.EvidOut == nil && o.EvidLimit <= 0 && !o.RecordDigest && o.A.MinBaseQ <= 0 && o.B.MinBaseQ <= 0 {
		segs := make([]*Segment, len(merged))
		for i, r := range merged {
			segs[i] = &Segment{Tid: r.Tid, Start: r.Start, End: r.End}
		}
		all, err := tilesOf(ctx, bf, segs, o.A.tileParts()|o.B.tileParts(), o.Threads, o.Prog)
		if err != nil {
			return err
		}
		if all != nil {
			for _, t := range tasks {
				t.tiles, t.chunks, t.cbytes, t.proof = pick(all, bf.ID, t.tid, t.ts, t.te), nil, 1, nil
			}
		}
	}
	var tb int64
	for _, t := range tasks {
		tb += t.cbytes
	}
	if cacheAll && blkCache.tooBig(tb) {
		for _, t := range tasks {
			t.bulk = true
		}
	}
	if o.Prog != nil {
		o.Prog.addTotal(tb)
	}
	// outputs
	gz := o.Gzip == "yes" || (o.Gzip != "no" && total > 10_000_000)
	ext := ""
	if gz {
		ext = ".gz"
	}
	writeTrack := [6]bool{}
	switch o.Tracks {
	case "none":
	case "delta":
		writeTrack[2], writeTrack[3], writeTrack[4] = true, true, true
	default:
		writeTrack = [6]bool{true, true, true, true, true, false}
	}
	if o.Tracks != "none" && o.needCounting() {
		writeTrack[5] = true
	}
	var trackW [6]*backWriter
	var closers []func() error
	if o.OutDir != "" {
		if err := os.MkdirAll(o.OutDir, 0o755); err != nil {
			return err
		}
		for k := range trackW {
			if !writeTrack[k] {
				continue
			}
			p := filepath.Join(o.OutDir, "depth_"+trackNames[k]+".bedGraph"+ext)
			w, cl, err := createOut(p, !gz, o.Threads)
			if err != nil {
				return err
			}
			hw := newHashWriter(w)
			setDigest(p, hw)
			bw := newBackWriter(hw)
			label := trackNames[k]
			switch k {
			case 0:
				label = "A: " + o.NameA
			case 1:
				label = "B: " + o.NameB
			}
			fmt.Fprintf(bw, "track type=bedGraph name=\"%s\" description=\"%s compare %s (0-based, half-open)\"\n", strings.ReplaceAll(label, "\"", "'"), headerTool, trackNames[k])
			trackW[k] = bw
			closers = append(closers, func() error {
				err := bw.close()
				if e := cl(); err == nil {
					err = e
				}
				return err
			})
			o.Outputs = append(o.Outputs, p)
		}
	}
	closeAll := func() error {
		var err error
		for _, c := range closers {
			if e := c(); err == nil {
				err = e
			}
		}
		closers = nil
		return err
	}
	defer closeAll()
	rgSample := readGroupSamples(bf)
	// run
	xt := make([]*xtask, len(tasks)) // orderedRun works on xtasks; map by index
	for i, t := range tasks {
		xt[i] = &xtask{tid: t.tid, ts: t.ts, te: t.te, reg: i}
	}
	cws := sync.Pool{New: func() any { return &cmpWorker{} }}
	work := func(w *worker, x *xtask) *taskOut {
		t := tasks[x.reg]
		cw := cws.Get().(*cmpWorker)
		defer cws.Put(cw)
		cw.w = w
		cw.rgSample = rgSample
		cw.opts = o
		co, err := cw.run(t, o, ivx, writeTrack, gz)
		if err != nil {
			return &taskOut{t: x, err: err}
		}
		return &taskOut{t: x, cmp: co}
	}
	// ordered consumer: merge interval parts, stream tracks and evidence
	var open [6]struct {
		tid int
		ok  bool
		trackRun
	}
	var line []byte
	flushRun := func(k int) error {
		r := &open[k]
		if !r.ok {
			return nil
		}
		r.ok = false
		line = fmt.Appendf(line[:0], "%s\t%d\t%d\t%d\n", bf.Refs[r.tid].Name, r.start, r.end, r.val)
		_, err := trackW[k].Write(line)
		return err
	}
	flips := flipMerger{out: o.FlipOut, open: make([]flipRun, nT)}
	// addRun takes the runs of a track in order; touching runs of one value
	// become one.
	addRun := func(k, tid int, r trackRun) error {
		run := &open[k]
		if run.ok && run.tid == tid && run.end == r.start && run.val == r.val {
			run.end = r.end
			return nil
		}
		if err := flushRun(k); err != nil {
			return err
		}
		run.tid, run.ok, run.trackRun = tid, true, r
		return nil
	}
	var last *proof
	consume := func(r *taskOut) error {
		c := r.cmp
		if p := c.t.proof; p != nil {
			if err := p.settle(last); err != nil {
				return err
			}
			last = p
		}
		for k := range trackW {
			tp := &c.tracks[k]
			if trackW[k] == nil || tp.n == 0 {
				continue
			}
			if err := addRun(k, c.t.tid, tp.first); err != nil {
				return err
			}
			if tp.n == 1 {
				continue
			}
			if err := flushRun(k); err != nil {
				return err
			}
			if err := trackW[k].send(*tp); err != nil {
				return err
			}
			if err := addRun(k, c.t.tid, tp.last); err != nil {
				return err
			}
		}
		for _, p := range c.parts {
			iv := p.iv
			iv.sumA += p.sumA
			iv.sumB += p.sumB
			iv.covA += p.covA
			iv.covB += p.covB
			iv.maxA = max(iv.maxA, p.maxA)
			iv.maxB = max(iv.maxB, p.maxB)
			for i := range p.lost {
				iv.lost[i] += p.lost[i]
				iv.gained[i] += p.gained[i]
			}
			iv.aOnly += p.aOnly
			iv.bOnly += p.bOnly
			iv.hA = mergeCounts(iv.hA, p.hA)
			iv.hB = mergeCounts(iv.hB, p.hB)
		}
		for iv, t := range c.reason {
			for k, a := range t.m {
				x := iv.reasons[k]
				if x == nil {
					x = &reasonAcc{}
					iv.reasons[k] = x
				}
				x.add(a)
			}
		}
		for i := range c.union {
			p := &c.union[i]
			o.Union.SumA += p.sumA
			o.Union.SumB += p.sumB
			o.Union.CovA += p.covA
			o.Union.CovB += p.covB
			o.Union.AOnly += p.aOnly
			o.Union.BOnly += p.bOnly
			for k := range p.lost {
				o.Union.Lost[k] += p.lost[k]
				o.Union.Gained[k] += p.gained[k]
			}
		}
		for k, a := range c.uniRsn.m {
			x := o.Union.Reasons[k]
			if x == nil {
				x = &reasonAcc{}
				o.Union.Reasons[k] = x
			}
			x.add(a)
		}
		for k := range c.flips {
			for i := range c.flips[k] {
				if err := flips.add(k, &c.flips[k][i]); err != nil {
					return err
				}
			}
		}
		o.ExceedN += c.excN
		if o.Exceed == nil {
			o.Exceed = c.exc
		}
		for i := 0; i < 2; i++ {
			o.Undet[i].identity += c.undet[i][0]
			o.Undet[i].mapq255 += c.undet[i][1]
			o.Undet[i].qual += c.undet[i][2]
			o.Reads[i] += c.reads[i]
		}
		for rg, t := range c.regRsn {
			for k, a := range t.m {
				x := o.RegionReasons[rg.ID][k]
				if x == nil {
					x = &reasonAcc{}
					o.RegionReasons[rg.ID][k] = x
				}
				x.add(a)
			}
		}
		o.EvidTotal += c.evidN
		if o.recHash != nil {
			o.recHash.Write(c.recSum)
			o.RecCount += c.recN
		}
		if len(c.evidText) > 0 {
			if _, err := o.EvidOut.Write(c.evidText); err != nil {
				return err
			}
		}
		if n := o.EvidLimit - len(o.Evid); n > 0 {
			o.Evid = append(o.Evid, c.evid[:min(n, len(c.evid))]...)
		}
		if o.Prog != nil {
			o.Prog.add(c.t.cbytes)
		}
		return nil
	}
	ahead := newTasksAhead(len(tasks), func(i int, need func(*BamFile, []Chunk)) {
		if tasks[i].tiles == nil {
			need(bf, tasks[i].chunks)
		}
	})
	if err := orderedRun(ctx, xt, o.Threads, bf, ahead, work, consume); err != nil {
		return err
	}
	if err := flips.flush(); err != nil {
		return err
	}
	for _, iv := range o.Intervals {
		o.Rows.addInterval(iv)
	}
	if !o.overlap { // disjoint intervals: the union is their sum
		u := o.Rows
		u.N, u.Reasons = o.Union.N, o.Union.Reasons
		o.Union = u
	}
	if len(o.Regions) == 1 {
		o.Union.Reasons = o.RegionReasons[0]
	}
	if o.overlap {
		o.Union.addReasons(o.Union.Reasons)
	}
	for k := range trackW {
		if trackW[k] != nil {
			if err := flushRun(k); err != nil {
				return err
			}
		}
	}
	return closeAll()
}

// run computes one task: per-base depth under both policies, the three
// parts of the difference, interval statistics and (owner) evidence.
func (cw *cmpWorker) run(t *cmpTask, o *CompareOpts, ivx *intervalIndex, writeTrack [6]bool, gz bool) (*cmpOut, error) {
	w := cw.w
	bf := o.File
	w.attach(bf)
	n := int(t.te - t.ts)
	grow := func(a []int32) []int32 {
		if cap(a) < n+1 {
			a = make([]int32, n+1)
		}
		a = a[:n+1]
		clear(a)
		return a
	}
	cw.dA, cw.dB, cw.both = grow(cw.dA), grow(cw.dB), grow(cw.both)
	// often nothing counts under one rule only: then the array stays as it is
	keep := func(a []int32, used *bool) []int32 {
		if *used && cap(a) > n {
			clear(a[:cap(a)])
		}
		*used = false
		if cap(a) < n+1 {
			a = make([]int32, n+1)
		}
		return a[:n+1]
	}
	cw.dAo, cw.dBo, cw.dC = keep(cw.dAo, &cw.hasAo), keep(cw.dBo, &cw.hasBo), keep(cw.dC, &cw.hasC)
	clear(cw.starts[:])
	if cw.pendA == nil {
		cw.pendA, cw.pendB = map[string]mateRec{}, map[string]mateRec{}
	}
	clear(cw.pendA)
	clear(cw.pendB)
	cw.ivT.reset()
	cw.rgT.reset()
	out := &cmpOut{t: t, reason: cw.ivT.all, regRsn: cw.rgT.all}
	out.uniRsn = &ivReasons{m: map[uint64]*reasonAcc{}}
	fa, fb := &o.A, &o.B
	ts, te := t.ts, t.te
	tid := int32(t.tid)
	sameRule := fa.CountDel == fb.CountDel && fa.MinBaseQ == fb.MinBaseQ
	needQual := fa.MinBaseQ > 0 || fb.MinBaseQ > 0
	ovCause := uint32(cntTransfer)
	if fa.NoOverlap != fb.NoOverlap || fa.OverlapFirst != fb.OverlapFirst {
		ovCause = cntOverlap
	}
	exact := o.exact[t.tid]
	wantEvid := o.Evidence || o.EvidOut != nil || o.EvidLimit > 0
	rgKey := bf.MultiRG
	add := func(d []int32, sp []span, v int32) {
		for _, b := range sp {
			if s, e := max(b.s, ts), min(b.e, te); s < e {
				d[s-ts] += v
				d[e-ts] -= v
			}
		}
	}
	// attribute records a differing record (owner task only) in every
	// region and interval where its contribution differs: records, net
	// read-bases, plus and minus; counting records are keyed by the causes
	// present in that region or interval, and each cause gets its own total.
	var plusC, minusC [nCauses]int64
	tally := func(m func() *ivReasons, kind int, mask uint32, s, e int64, union bool) {
		var plus, minus int64
		plusC, minusC = [nCauses]int64{}, [nCauses]int64{}
		for _, p := range cw.parts {
			var n int64
			if union {
				n = lenIn(p.sp, exact)
			} else {
				n = clippedLen(p.sp, s, e)
			}
			if n == 0 {
				continue
			}
			if p.sign > 0 {
				plus += n
			} else {
				minus += n
			}
			if kind == kindCounting {
				for c := 0; c < nCauses; c++ {
					if p.cause == 1<<c {
						if p.sign > 0 {
							plusC[c] += n
						} else {
							minusC[c] += n
						}
					}
				}
			}
		}
		if plus == 0 && minus == 0 {
			return
		}
		bases := plus - minus
		to := m()
		if kind == kindCounting {
			mask = 0
			for c := 0; c < nCauses; c++ {
				if plusC[c] != 0 || minusC[c] != 0 {
					mask |= 1 << c
					to.add(kindCause<<32|uint64(1<<c), plusC[c]-minusC[c], plusC[c], minusC[c])
				}
			}
		} else if kind == kindBOnly {
			bases = minus
		}
		to.add(uint64(kind)<<32|uint64(mask), bases, plus, minus)
	}
	attribute := func(kind int, mask uint32) {
		lo, hi := int64(math.MaxInt64), int64(-1)
		for _, p := range cw.parts {
			for _, b := range p.sp {
				lo, hi = min(lo, b.s), max(hi, b.e)
			}
		}
		if hi <= lo {
			return
		}
		o.regx.each(t.tid, lo, hi, func(rg *cmpInterval) {
			tally(func() *ivReasons { return cw.rgT.of(rg) }, kind, mask, rg.Start, rg.End, false)
		})
		ivx.each(t.tid, lo, hi, func(iv *cmpInterval) {
			tally(func() *ivReasons { return cw.ivT.of(iv) }, kind, mask, iv.Start, iv.End, false)
		})
		if len(o.Regions) > 1 {
			tally(func() *ivReasons { return out.uniRsn }, kind, mask, 0, 0, true)
		}
	}
	// Most records count, and count the same, under both rules. Where flag and
	// MAPQ decide that, they go to one array, which is added to A and B at the
	// end.
	byFlags := !fa.needQual() && !fb.needQual() // but for MAPQ 255 and missing base qualities
	common := sameRule && !needQual && byFlags
	overlap := fa.NoOverlap || fb.NoOverlap
	// The others go a quick way or a general one (cmpsets.go); only the latter
	// knows the evidence.
	sets := &cw.sets
	sets.begin(ts, te, fa, fb)
	exA, inA, qA := fa.flagsAndMapQ()
	exB, inB, qB := fb.flagsAndMapQ()
	var ops cigarOps
	ops.init(fa.CountDel)
	// mateNear: the overlap of mates may matter: the mate starts within this
	// alignment, or a pending record says that its mate starts here
	mateNear := func(a *cmpRead, end int64) bool {
		if a.flag&fPaired == 0 || a.flag&(fSecondary|fSupp) != 0 || a.p != nil && a.p.id == 0 {
			return false
		}
		if cw.starts.has(a.pos) {
			return true
		}
		_, inside := a.mate(end)
		return inside
	}
	// near is the same for a record; without looking at the CIGAR if possible
	near := func(rec []byte, pos int64, flag uint16) bool {
		if flag&fPaired == 0 || flag&(fSecondary|fSupp) != 0 {
			return false
		}
		if cw.starts.has(pos) {
			return true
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
	exAll, inAll, qAll := exA|exB, inA|inB, max(qA, qB)
	// A read counts when it meets a compared region between its start and its
	// last counted base (at end). Tasks also cover the gaps between nearby
	// regions; without a gap every read that reaches ts does.
	gaps := true
	if k := firstRegion(exact, ts); k < len(exact) && exact[k].Start <= ts && exact[k].End >= te {
		gaps = false
	}
	hits := func(pos, end int64) bool { return !gaps || meets(exact, pos, end) }
	// reads, and undeterminable attributes of reads that pass every other
	// condition; reachA and reachB: the record counts something from ts on
	// and hits the regions
	countReads := func(reachA, reachB bool, eA, eB recordEval) {
		for i, ev := range [2]recordEval{eA, eB} {
			if i == 0 && !reachA || i == 1 && !reachB {
				continue
			}
			if ev.mask == 0 {
				out.reads[i]++
			}
			if ev.unknown && ev.mask&^rIdentityUnknown == 0 {
				out.undet[i][0]++
			}
			if ev.mq255 && ev.mask&^rMapQ255 == 0 {
				out.undet[i][1]++
			}
			if ev.noQual && ev.mask&^rBaseQualUnknown == 0 {
				out.undet[i][2]++
			}
		}
	}
	tallyReg := func(rg *cmpInterval) { sets.tally(rg, &cw.rgT) }
	tallyIv := func(iv *cmpInterval) { sets.tally(iv, &cw.ivT) }
	// one counts an alignment that starts before te
	one := func(a *cmpRead) {
		pos, cig, flag := a.pos, a.cig, a.flag
		if mq := int(a.mapq); common && mq != 255 {
			passA := flag&exA == 0 && flag&inA == inA && mq >= qA
			passB := flag&exB == 0 && flag&inB == inB && mq >= qB
			if !passA && !passB {
				return
			}
			if passA && passB && (!overlap || len(cig) == 4 && !mateNear(a, pos+int64(le32(cig)>>4))) {
				if e := ops.add(cw.both, pos-ts, cig); e > 0 && a.owner && hits(pos, ts+e) {
					out.reads[0]++
					out.reads[1]++
				}
				return
			}
		}
		var qual []byte
		if needQual {
			qual = recQual(a.rec)
		}
		var eA, eB recordEval
		pass := false // under both rules, as flag and MAPQ tell
		if mq := int(a.mapq); byFlags && mq != 255 && (qual != nil || !needQual) {
			pass = flag&(exA|exB) == 0 && flag&(inA|inB) == inA|inB && mq >= max(qA, qB)
		}
		if !pass {
			eA, eB = evalPolicy(a, fa), evalPolicy(a, fb)
		}
		passA, passB := eA.mask == 0, eB.mask == 0
		if !wantEvid {
			l, ok := setCigar(cig)
			end := pos + int64(l.ref)
			if ok && (qual == nil || l.query <= len(qual)) && !(overlap && mateNear(a, end)) {
				if a.owner {
					lastA, lastB := lastCounted(cig, qual, end, l.query, fa.MinBaseQ, fa.CountDel), lastCounted(cig, qual, end, l.query, fb.MinBaseQ, fb.CountDel)
					countReads(lastA > ts && hits(pos, lastA), lastB > ts && hits(pos, lastB), eA, eB)
				}
				if passA || passB {
					sets.pos, sets.cigarLens = pos, l
					if sets.add(cw, cig, qual, passA, passB, eA.mask, eB.mask) && a.owner {
						o.regx.each(t.tid, pos, end, tallyReg)
						ivx.each(t.tid, pos, end, tallyIv)
						if len(o.Regions) > 1 {
							sets.tallyIn(exact, out.uniRsn)
						}
					}
				}
				return
			}
		}
		same := sameRule || (qual == nil && fa.CountDel == fb.CountDel)
		var x int64
		cw.blA, x = appendBlocks(cw.blA[:0], pos, cig, fa.CountDel, qual, fa.MinBaseQ)
		if same {
			cw.blB = append(cw.blB[:0], cw.blA...)
		} else {
			cw.blB, _ = appendBlocks(cw.blB[:0], pos, cig, fb.CountDel, qual, fb.MinBaseQ)
		}
		endA, endB := spanEnd(cw.blA), spanEnd(cw.blB)
		reach := [2]bool{endA > ts, endB > ts}
		if !reach[0] && !reach[1] && !((fa.OverlapFirst || fb.OverlapFirst) && x > ts) {
			return
		}
		if a.owner {
			countReads(reach[0] && hits(pos, endA), reach[1] && hits(pos, endB), eA, eB)
		}
		if !passA && !passB {
			return
		}
		// mate overlap under each policy (the first mate keeps its bases)
		cw.ovA, cw.ovB = cw.ovA[:0], cw.ovB[:0]
		cw.hasMate = false
		if overlap && flag&fPaired != 0 && flag&(fSecondary|fSupp) == 0 && (a.p == nil || a.p.id != 0) {
			if a.p != nil {
				cw.key = binary.LittleEndian.AppendUint64(cw.key[:0], a.p.id)
			} else {
				cw.key = mateKey(cw.key[:0], a.rec, rgKey)
			}
			mpos, inside := a.mate(x)
			end := flag & (fRead1 | fRead2)
			mateCheck := func(f *Filter, pend map[string]mateRec, bl []span, ov *[]span) {
				if mr, ok := pend[string(cw.key)]; ok && mr.readEnd != end && mr.mpos == pos && mr.pos == mpos {
					*ov = overlapSpans(*ov, mr.blocks, bl)
					cw.mateV, cw.hasMate = mr.voff, true
					delete(pend, string(cw.key))
				} else if inside {
					pend[string(cw.key)] = mateRec{blocks: f.forMate(bl, pos, x), pos: pos, mpos: mpos, readEnd: end, voff: a.voff}
					cw.starts.add(mpos)
				}
			}
			if passA && fa.NoOverlap && (reach[0] || fa.OverlapFirst) {
				mateCheck(fa, cw.pendA, cw.blA, &cw.ovA)
			}
			if passB && fb.NoOverlap && (reach[1] || fb.OverlapFirst) {
				mateCheck(fb, cw.pendB, cw.blB, &cw.ovB)
			}
		}
		if passA {
			add(cw.dA, cw.blA, 1)
			add(cw.dA, cw.ovA, -1)
		}
		if passB {
			add(cw.dB, cw.blB, 1)
			add(cw.dB, cw.ovB, -1)
		}
		class := 0
		var mask uint32
		cw.parts = cw.parts[:0]
		switch {
		case passA && !passB:
			cw.hasAo = true
			add(cw.dAo, cw.blA, 1)
			add(cw.dAo, cw.ovA, -1)
			cw.cA = spanSub(cw.cA[:0], cw.blA, cw.ovA)
			cw.cB = cw.cB[:0]
			if spansMeet(cw.cA, exact) {
				class, mask = kindAOnly, eB.mask
				cw.parts = append(cw.parts, attrPart{cw.cA, 1, 0})
			}
		case passB && !passA:
			cw.hasBo = true
			add(cw.dBo, cw.blB, 1)
			add(cw.dBo, cw.ovB, -1)
			cw.cA = cw.cA[:0]
			cw.cB = spanSub(cw.cB[:0], cw.blB, cw.ovB)
			if spansMeet(cw.cB, exact) {
				class, mask = kindBOnly, eA.mask
				cw.parts = append(cw.parts, attrPart{cw.cB, -1, 0})
			}
		default: // both eligible: differences of counting rules
			if same && spansEqual(cw.ovA, cw.ovB) {
				break
			}
			cw.cA = spanSub(cw.cA[:0], cw.blA, cw.ovA)
			cw.cB = spanSub(cw.cB[:0], cw.blB, cw.ovB)
			if spansEqual(cw.cA, cw.cB) {
				break
			}
			cw.hasC = true
			add(cw.dC, cw.cA, 1)
			add(cw.dC, cw.cB, -1)
			cw.countingParts(pos, cig, fa.CountDel != fb.CountDel, !same && fa.MinBaseQ != fb.MinBaseQ, ovCause)
			for _, p := range cw.parts {
				if spansMeet(p.sp, exact) {
					class = kindCounting
					break
				}
			}
		}
		if class != 0 && a.owner {
			attribute(class, mask)
			if wantEvid {
				cw.evidence(out, t, a.rec, cig, a.voff, pos, class, eA, eB, ivx)
			}
		}
	}
	owns := func(pos int64) bool { return pos >= ts || t.first && pos >= t.prevEnd }
	stop, lim := false, t.proof.limit()
	var rd cmpRead
	cb := func(rec []byte, voff uint64) bool {
		w.prof.records++
		if rt := int32(le32(rec)); rt != tid {
			stop = rt > tid || rt < 0
			return !stop
		}
		pos := int64(int32(le32(rec[4:])))
		if pos >= te {
			stop = true
			return false
		}
		owner := owns(pos)
		if !owner {
			w.prof.reparsed++
		} else if o.RecordDigest && meets(exact, pos, recordEnd(rec, pos)) {
			sum := sha256.Sum256(rec)
			out.recSum = append(out.recSum, sum[:]...)
			out.recN++
		}
		flag, mq := le16(rec[14:]), int(rec[9])
		if common && mq != 255 && flag&exAll == 0 && flag&inAll == inAll && mq >= qAll && (!overlap || !near(rec, pos, flag)) {
			// what one does with most records
			nc := int(le16(rec[12:]))
			if co := 32 + int(rec[8]); nc != 2 && co+4*nc <= len(rec) && int32(le32(rec[16:])) >= 0 {
				e := ops.add(cw.both, pos-ts, rec[co:co+4*nc])
				if e > 0 && owner && hits(pos, ts+e) {
					out.reads[0]++
					out.reads[1]++
				}
				if e > lim {
					t.proof.reaches(voff)
				}
				return true
			}
		}
		if cig, ok := recordCigar(rec); ok {
			if lim < math.MaxInt64 && pos-ts+cigarRefLen(cig) > lim {
				t.proof.reaches(voff)
			}
			rd.pos, rd.flag, rd.mapq, rd.owner, rd.cig, rd.rec, rd.voff = pos, flag, uint8(mq), owner, cig, rec, voff
			one(&rd)
		}
		return true
	}
	if t.tiles != nil {
		quals := fa.needQual() || fb.needQual()
		eachAlignment(t.tiles, ts, te, func(pos int64, r uint64, tl *tile, i int) {
			a := cmpRead{pos: pos, flag: tl.flags[r>>recFlag&255], mapq: uint8(r >> recMapQ), owner: owns(pos)}
			if r>>recOps&1 == 0 {
				cw.op[0] = uint32(r>>recLen)<<4 | cMatch
				a.cig = bytesOf(cw.op[:])
			} else {
				a.cig = tl.cigar(r)
			}
			if quals {
				a.q = &tl.quals[i]
			}
			if overlap {
				a.p = &tl.pairs[i]
			}
			one(&a)
		})
	}
	w.rr.share, w.rr.bulk = t.share, t.bulk
	if !wantEvid && !o.RecordDigest {
		w.rr.need = o.A.cramNeed() | o.B.cramNeed()
	}
	defer func() { w.rr.bulk, w.rr.need = false, cnAll }()
	var t0 time.Time
	var r0, i0 int64
	if prof.on {
		t0, r0, i0 = time.Now(), w.rr.br.tRead, w.rr.tInflate
	}
	if t.proof != nil {
		if err := w.rr.read(t.proof, &stop, func(beg, end uint64) error { return w.rr.scan(beg, end, cb) }); err != nil {
			return nil, err
		}
	}
	if prof.on {
		d := int64(time.Since(t0))
		w.fillNs += d
		prof.tParse.Add(d - (w.rr.br.tRead - r0) - (w.rr.tInflate - i0))
	}
	// per-base pass: depth arrays, tracks, interval parts
	sets.finish(cw)
	addTo(cw.dA[:n], cw.both)
	addTo(cw.dB[:n], cw.both)
	for _, x := range [...]struct {
		d    []int32
		used bool
	}{{cw.dA, true}, {cw.dB, true}, {cw.dAo, cw.hasAo}, {cw.dBo, cw.hasBo}, {cw.dC, cw.hasC && writeTrack[5]}} {
		if x.used {
			cumsum(x.d[:n], x.d[:n], 0)
		}
	}
	arr := [6][]int32{cw.dA, cw.dB, nil, cw.dAo, cw.dBo, cw.dC}
	if writeTrack[2] {
		if cap(cw.delta) < n {
			cw.delta = make([]int32, n)
		}
		arr[2] = cw.delta[:n]
		subtract(arr[2], cw.dA, cw.dB)
	}
	exactT := o.exact[t.tid]
	name := bf.Refs[t.tid].Name
	for k := 0; k < 6; k++ {
		if !writeTrack[k] || n == 0 {
			continue
		}
		tt := &cw.track
		tt.begin(name, gz)
		// runs inside the compared regions only (tasks may span gaps)
		for r := firstRegion(exactT, ts); r < len(exactT) && exactT[r].Start < te; r++ {
			s0, e0 := int(max(exactT[r].Start, ts)-ts), int(min(exactT[r].End, te)-ts)
			at := ts + int64(s0)
			runs(arr[k][s0:e0], func(i, j int, v int32) {
				tt.add(trackRun{at + int64(i), at + int64(j), v})
			})
		}
		out.tracks[k] = tt.done()
	}
	ivx.each(t.tid, ts, te, func(iv *cmpInterval) {
		s, e := max(iv.Start, ts)-ts, min(iv.End, te)-ts
		p := cw.part(o.Thresholds, int(s), int(e))
		p.iv = iv
		p.hA = cw.counts(cw.dA[s:e], p.minA, p.maxA)
		p.hB = cw.counts(cw.dB[s:e], p.minB, p.maxB)
		out.parts = append(out.parts, p)
	})
	if o.FlipOut != nil {
		out.flips = make([][]flipRun, len(o.Thresholds))
	}
	for r := firstRegion(exactT, ts); r < len(exactT) && exactT[r].Start < te; r++ {
		s, e := int(max(exactT[r].Start, ts)-ts), int(min(exactT[r].End, te)-ts)
		if o.overlap {
			out.union = append(out.union, cw.part(o.Thresholds, s, e))
		}
		if o.CheckLE {
			for i := s; i < e; i++ {
				if cw.dB[i] > cw.dA[i] {
					if out.excN == 0 {
						out.exc = &exceedAt{t.tid, ts + int64(i), cw.dA[i], cw.dB[i]}
					}
					out.excN++
				}
			}
		}
		for k := range out.flips {
			out.flips[k] = appendFlips(out.flips[k], cw.dA[s:e], cw.dB[s:e], uint32(min(o.Thresholds[k], math.MaxInt32)), t.tid, ts+int64(s), o.FlipAll)
		}
	}
	return out, nil
}

// part sums the task-local positions [s, e): depths, covered bases, maxima,
// threshold changes and the two exclusive parts.
func (cw *cmpWorker) part(thr []int, s, e int) ivPart {
	p := ivPart{lost: make([]int64, len(thr)), gained: make([]int64, len(thr))}
	dA, dB, n := cw.dA[s:e], cw.dB[s:e], int64(e-s)
	sA, sB := depStat(dA), depStat(dB)
	p.sumA, p.covA, p.minA, p.maxA = sA.sum, n-int64(sA.zeros), sA.mn, sA.mx
	p.sumB, p.covB, p.minB, p.maxB = sB.sum, n-int64(sB.zeros), sB.mn, sB.mx
	for k, T := range thr {
		if int64(T) <= math.MaxInt32 {
			p.lost[k], p.gained[k] = crossings(dA, dB, int32(max(T, 0)))
		}
	}
	if cw.hasAo {
		p.aOnly = int64(depStat(cw.dAo[s:e]).sum)
	}
	if cw.hasBo {
		p.bOnly = int64(depStat(cw.dBo[s:e]).sum)
	}
	return p
}

func spansEqual(a, b []span) bool {
	if len(a) != len(b) {
		return false
	}
	for i := range a {
		if a[i] != b[i] {
			return false
		}
	}
	return true
}

// counts turns the depths of an interval part, which lie between lo and hi,
// into sorted (depth, count) pairs: a counting array when the range is small,
// else a sort.
func (cw *cmpWorker) counts(d []int32, lo, hi uint32) []hiCount {
	if len(d) == 0 {
		return nil
	}
	mn, mx := int32(lo), int32(hi)
	var out []hiCount
	if r := int(mx-mn) + 1; r <= 4*len(d)+1024 {
		// two tables: equal depths in a row do not wait for each other
		if cap(cw.vals) < 2*r {
			cw.vals = make([]uint32, 2*r)
		}
		c := cw.vals[:2*r]
		clear(c)
		c1 := c[r:]
		c0 := c[:len(c1)]
		i := 0
		for ; i+1 < len(d); i += 2 {
			c0[d[i]-mn]++
			c1[d[i+1]-mn]++
		}
		if i < len(d) {
			c0[d[i]-mn]++
		}
		if cap(cw.pairs)-len(cw.pairs) < r { // the lists of many intervals in one piece of memory
			cw.pairs = make([]hiCount, 0, max(r, 4096))
		}
		out = cw.pairs[len(cw.pairs):]
		for i, k := range c0 {
			if k += c1[i]; k > 0 {
				out = append(out, hiCount{uint32(int(mn) + i), uint64(k)})
			}
		}
		cw.pairs = cw.pairs[:len(cw.pairs)+len(out)]
		return out[:len(out):len(out)]
	}
	v := make([]uint32, len(d))
	for i, x := range d {
		v[i] = uint32(x)
	}
	sort.Slice(v, func(i, j int) bool { return v[i] < v[j] })
	for i := 0; i < len(v); {
		j := i
		for j < len(v) && v[j] == v[i] {
			j++
		}
		out = append(out, hiCount{v[i], uint64(j - i)})
		i = j
	}
	return out
}

func mergeCounts(a, b []hiCount) []hiCount {
	if len(a) == 0 {
		return b
	}
	if len(b) == 0 {
		return a
	}
	out := make([]hiCount, 0, len(a)+len(b))
	i, j := 0, 0
	for i < len(a) || j < len(b) {
		switch {
		case j >= len(b) || (i < len(a) && a[i].d < b[j].d):
			out = append(out, a[i])
			i++
		case i >= len(a) || b[j].d < a[i].d:
			out = append(out, b[j])
			j++
		default:
			out = append(out, hiCount{a[i].d, a[i].c + b[j].c})
			i++
			j++
		}
	}
	return out
}

// quantileOf is the nearest-rank p-quantile of n values given as counts.
func quantileOf(h []hiCount, p float64, n int64) uint32 {
	target := uint64(math.Ceil(p * float64(n)))
	if target < 1 {
		target = 1
	}
	var cum uint64
	for _, x := range h {
		cum += x.c
		if cum >= target {
			return x.d
		}
	}
	if len(h) > 0 {
		return h[len(h)-1].d
	}
	return 0
}

// readGroupSamples maps read-group IDs to sample names from the header.
func readGroupSamples(bf *BamFile) map[string]string {
	m := map[string]string{}
	for _, line := range strings.Split(bf.Header, "\n") {
		if !strings.HasPrefix(line, "@RG") {
			continue
		}
		var id, sm string
		for _, f := range strings.Split(strings.TrimRight(line, "\r"), "\t")[1:] {
			if strings.HasPrefix(f, "ID:") {
				id = f[3:]
			} else if strings.HasPrefix(f, "SM:") {
				sm = f[3:]
			}
		}
		if id != "" {
			m[id] = sm
		}
	}
	return m
}

var cigarChars = "MIDNSHP=X"

func appendCigar(b, cig []byte) []byte {
	if len(cig) == 0 {
		return append(b, '*')
	}
	for i := 0; i+4 <= len(cig); i += 4 {
		c := le32(cig[i:])
		b = appendDec(b, uint64(c>>4))
		if op := c & 15; op < 9 {
			b = append(b, cigarChars[op])
		} else {
			b = append(b, '?')
		}
	}
	return b
}

// identityInfo returns a record's identity and where it came from.
func identityInfo(rec, cig []byte) (float64, string) {
	cs := cigarStats(cig)
	q := readQualTags(auxData(rec))
	src := "unknown"
	switch {
	case q.hasNM:
		src = "NM"
	case !cs.hasM:
		src = "=X"
	case q.hasDe:
		src = "de"
	}
	id, ok := identity(&cs, &q)
	if !ok {
		return math.NaN(), src
	}
	return id, src
}

const evidHeader = "#interval_ids\tsample\tread_group\tqname\tread_end\trecord_id\trecord_key\tchrom\tstart\tend\tflag\tmapq\tcigar" +
	"\taligned_bases\tidentity\tidentity_source\tHP\tPS\tSA\tstatus_A\tstatus_B\tclass\treasons\tundetermined" +
	"\tbases_A\tbases_B\tdelta\tplus\tminus\tmate_record\tsegments_A\tsegments_B\n"

var classNames = [5]string{"", "A_only", "B_only", "counting", "counting_any"}

// evidence formats one differing record (owner task only). Bases and
// segments are its contributions c_A and c_B inside the compared regions
// (0-based, half-open); plus and minus are the positions counted under one
// policy only; record_id is the BGZF virtual offset of the record,
// record_key its content key, and mate_record the virtual offset of the
// mate whose overlap was subtracted from it.
func (cw *cmpWorker) evidence(out *cmpOut, t *cmpTask, rec, cig []byte, voff uint64, pos int64, class int, eA, eB recordEval, ivx *intervalIndex) {
	o := cw.opts
	out.evidN++
	if o.EvidOut == nil && len(out.evid) >= o.EvidLimit {
		return // counted, but not shown
	}
	exact := o.exact[t.tid]
	cw.clip[0] = clipTo(cw.clip[0][:0], cw.cA, exact)
	cw.clip[1] = clipTo(cw.clip[1][:0], cw.cB, exact)
	inA, inB := cw.clip[0], cw.clip[1]
	var plus, minus int64
	var causes uint32
	lo, hi := int64(math.MaxInt64), int64(-1)
	for _, p := range cw.parts {
		cw.clip[2] = clipTo(cw.clip[2][:0], p.sp, exact)
		c := cw.clip[2]
		n := totalLen(c)
		if n == 0 {
			continue
		}
		if p.sign > 0 {
			plus += n
		} else {
			minus += n
		}
		causes |= p.cause
		lo, hi = min(lo, c[0].s), max(hi, c[len(c)-1].e)
	}
	nA, nB := totalLen(inA), totalLen(inB)
	b := cw.evidBuf[:0]
	// intervals in which the record's contribution differs
	var ids []int
	if hi > lo {
		ivx.each(t.tid, lo, hi, func(iv *cmpInterval) {
			for _, p := range cw.parts {
				if clippedLen(p.sp, iv.Start, iv.End) > 0 {
					ids = append(ids, iv.ID)
					return
				}
			}
		})
	}
	sort.Ints(ids)
	switch {
	case len(ids) == 0:
		b = append(b, '-')
	case len(ids) > 20:
		b = fmt.Appendf(b, "%d..%d(%d)", ids[0], ids[len(ids)-1], len(ids))
	default:
		for i, id := range ids {
			if i > 0 {
				b = append(b, ',')
			}
			b = strconv.AppendInt(b, int64(id), 10)
		}
	}
	aux := auxData(rec)
	rg, hasRG := auxString(aux, 'R', 'G')
	sample := o.File.Sample
	if hasRG {
		if sm, ok := cw.rgSample[string(rg)]; ok && sm != "" {
			sample = sm
		}
	}
	b = append(b, '\t')
	b = append(b, tsvSafe(sample)...)
	b = append(b, '\t')
	if hasRG {
		b = append(b, tsvSafe(string(rg))...)
	} else {
		b = append(b, '-')
	}
	b = append(b, '\t')
	b = append(b, rec[32:32+int(rec[8])-1]...)
	flag := le16(rec[14:])
	b = append(b, '\t')
	switch {
	case flag&fRead1 != 0:
		b = append(b, '1')
	case flag&fRead2 != 0:
		b = append(b, '2')
	default:
		b = append(b, '0')
	}
	var key string
	cw.key, key = recordKey(cw.key, rec, cig, o.File.Refs)
	b = strconv.AppendUint(append(b, "\tv:"...), voff, 16)
	b = append(append(b, '\t'), key...)
	b = append(append(b, '\t'), o.File.Refs[t.tid].Name...)
	b = appendInt(append(b, '\t'), pos)
	b = appendInt(append(b, '\t'), pos+cigarRefLen(cig))
	b = appendInt(append(b, '\t'), int64(flag))
	b = appendInt(append(b, '\t'), int64(rec[9]))
	b = append(b, '\t')
	b = appendCigar(b, cig)
	cs := cigarStats(cig)
	b = append(b, '\t')
	b = appendInt(b, cs.aln+cs.ins)
	id, src := identityInfo(rec, cig)
	b = append(b, '\t')
	if math.IsNaN(id) {
		b = append(b, "NA"...)
	} else {
		b = appendFix(b, id, 4)
	}
	b = append(b, '\t')
	b = append(b, src...)
	for _, tg := range [2][2]byte{{'H', 'P'}, {'P', 'S'}} {
		b = append(b, '\t')
		if v, ok := auxIntTag(aux, tg[0], tg[1]); ok {
			b = strconv.AppendInt(b, v, 10)
		} else {
			b = append(b, '.')
		}
	}
	b = append(b, '\t')
	if sa, ok := auxString(aux, 'S', 'A'); ok {
		b = strconv.AppendInt(b, int64(strings.Count(string(sa), ";")), 10)
	} else {
		b = append(b, '0')
	}
	status := func(ev recordEval) string {
		if ev.mask == 0 {
			return "pass"
		}
		return "excluded"
	}
	b = append(b, '\t')
	b = append(b, status(eA)...)
	b = append(b, '\t')
	b = append(b, status(eB)...)
	b = append(b, '\t')
	b = append(b, classNames[class]...)
	b = append(b, '\t')
	reason := "-"
	switch class {
	case kindAOnly:
		reason = reasonString(eB.mask)
	case kindBOnly:
		reason = reasonString(eA.mask)
	case kindCounting:
		reason = causeString(causes)
	}
	b = append(b, reason...)
	var und []string
	if eA.unknown || eB.unknown {
		und = append(und, "identity_unknown")
	}
	if eA.mq255 || eB.mq255 {
		und = append(und, "mapq255")
	}
	if eA.noQual || eB.noQual {
		und = append(und, "base_quality_unknown")
	}
	b = append(b, '\t')
	if len(und) == 0 {
		b = append(b, '-')
	} else {
		b = append(b, strings.Join(und, "+")...)
	}
	for _, v := range [...]int64{nA, nB, nA - nB, plus, minus} {
		b = appendInt(append(b, '\t'), v)
	}
	b = append(b, '\t')
	if cw.hasMate {
		b = strconv.AppendUint(append(b, "v:"...), cw.mateV, 16)
	} else {
		b = append(b, '-')
	}
	for _, sp := range [2][]span{inA, inB} {
		b = append(b, '\t')
		b = appendSpanList(b, sp)
	}
	b = append(b, '\n')
	cw.evidBuf = b
	if o.EvidOut != nil {
		out.evidText = append(out.evidText, b...)
	}
	if len(out.evid) < o.EvidLimit {
		out.evid = append(out.evid, string(b))
	}
}

// appendSpanList writes spans as "s-e;s-e", or "-" when there are none.
func appendSpanList(b []byte, sp []span) []byte {
	if len(sp) == 0 {
		return append(b, '-')
	}
	for i, x := range sp {
		if i > 0 {
			b = append(b, ';')
		}
		b = appendInt(b, x.s)
		b = append(b, '-')
		b = appendInt(b, x.e)
	}
	return b
}

func tsvSafe(s string) string {
	if s == "" {
		return "-"
	}
	return strings.Map(func(c rune) rune {
		if c == '\t' || c == '\n' || c == '\r' {
			return ' '
		}
		return c
	}, s)
}
