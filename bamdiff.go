package main

// bamdiff: the same reads aligned twice to the same reference. First the
// depth of both files, base by base; then, for the bases that differ, the
// reads behind them: records are matched by read group, read name and read
// end, and by their alignment, and every record that adds different bases
// in the two files is put in one class. The classes add up to the
// difference in depth exactly.

import (
	"bufio"
	"cmp"
	"context"
	"encoding/binary"
	"errors"
	"flag"
	"fmt"
	"hash/maphash"
	"math"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

type bamdiffJob struct {
	bf        [2]*BamFile
	shown     [2]string
	rule      [2]Policy
	f         [2]Filter
	thr       []int
	regions   []Region // in the references of file 1
	tid2      map[int]int
	bedPath   string
	search    string // file | region
	gzip      string
	identity  string
	annot     *Annotation
	annotPath string
	fig       figArgs
	argv      []string
	replayOf  string

	useRG bool
	notes []string
}

// classes of a record pair, in the order they are reported
const (
	dcMoved = iota
	dcRealigned
	dcFilter
	dcMate
	dcExtra
	dcUnmapped1
	dcUnmapped2
	dcOnly1
	dcOnly2
	dcElsewhere
	dcAmbiguous
	nDiffClasses = iota
)

var diffNames = [nDiffClasses]string{"moved", "realigned", "filter_changed", "mate_changed", "extra_alignment",
	"unmapped_in_1", "unmapped_in_2", "only_in_1", "only_in_2", "not_in_region", "ambiguous"}

var diffZh = [nDiffClasses]string{"位置改变", "起点相同但 CIGAR 不同", "比对相同但过滤结果不同", "比对相同，因配对另一端而计入不同", "只在一个文件中有的补充/次要比对",
	"在 BAM 1 中未比对", "在 BAM 2 中未比对", "只在 BAM 1 中有此 read", "只在 BAM 2 中有此 read", "另一文件的比较区域内没有（未全文件查找）", "多解，无法唯一匹配"}

// diffRec is one alignment record as bamdiff sees it.
type diffRec struct {
	key   string // [read group NUL] name
	end   uint8  // 0, 1, 2
	flag  uint16
	mapq  uint8
	tid   int // reference of its own file
	pos   int64
	cigar string
	mask  uint32 // why the rule leaves it out
	bl    []span // what it counts inside the compared regions
	bases int64
	hash  uint64
	out   bool // found by the search of the whole file, outside the regions
}

// shape is the CIGAR without the distinction between matches and mismatches,
// which some aligners write (=, X) and CRAM files do not keep.
func (r *diffRec) shape() string {
	if !strings.ContainsAny(r.cigar, "=X") {
		return r.cigar
	}
	var b []byte
	n, m := int64(0), int64(0)
	for i := 0; i < len(r.cigar); i++ {
		switch c := r.cigar[i]; {
		case c >= '0' && c <= '9':
			n = n*10 + int64(c-'0')
			continue
		case c == '=' || c == 'X' || c == 'M':
			m += n
		default:
			if m > 0 {
				b = append(strconv.AppendInt(b, m, 10), 'M')
				m = 0
			}
			b = append(strconv.AppendInt(b, n, 10), c)
		}
		n = 0
	}
	if m > 0 {
		b = append(strconv.AppendInt(b, m, 10), 'M')
	}
	return string(b)
}

func (r *diffRec) strand() byte {
	if r.flag&16 != 0 {
		return '-'
	}
	return '+'
}

// kind: primary, supplementary or secondary alignment
func (r *diffRec) kind() string {
	switch {
	case r.flag&fSecondary != 0:
		return "secondary"
	case r.flag&fSupp != 0:
		return "supplementary"
	}
	return "primary"
}

func (r *diffRec) primary() bool { return r.flag&(fSecondary|fSupp) == 0 }

func (r *diffRec) readEnd() int64 { // end on the reference
	x := r.pos
	n := int64(0)
	for i := 0; i < len(r.cigar); i++ {
		c := r.cigar[i]
		if c >= '0' && c <= '9' {
			n = n*10 + int64(c-'0')
			continue
		}
		if strings.IndexByte("MDN=X", c) >= 0 {
			x += n
		}
		n = 0
	}
	return x
}

// diffRow is a matched (or unmatched) record of the two files.
type diffRow struct {
	class int
	r     [2]*diffRec
	note  string
}

func (d *diffRow) bases(k int) int64 {
	if d.r[k] == nil {
		return 0
	}
	return d.r[k].bases
}

var diffSeed = maphash.MakeSeed()

// eachRecord visits every record whose alignment meets the regions once, in
// parallel, with what it counts under the rule inside the regions (mate
// overlaps taken off the second end, as everywhere).
func eachRecord(ctx context.Context, bf *BamFile, regions []Region, f *Filter, useRG bool, threads int, fn func(rec []byte, r *diffRec)) error {
	ix := bf.index()
	if ix == nil {
		return errNoIndex
	}
	exact := map[int][]Region{}
	for _, r := range mergeRegions(regions) {
		exact[r.Tid] = append(exact[r.Tid], r)
	}
	merged := mergeRegionsGap(regions, regionGap(bf))
	var total int64
	for _, r := range merged {
		total += r.End - r.Start
	}
	lens := limitsFor(bf)
	cut := newCutter(taskSize(total, 1, threads, lens), 1, total, threads, lens)
	var tasks []*task
	prevEnd := map[*task]int64{}
	last := map[int]int64{}
	for _, r := range merged {
		pe, ok := last[r.Tid]
		if !ok {
			pe = -1
		}
		for s := r.Start; s < r.End; {
			e := cut.next(s, r.End)
			t := &task{file: bf, seg: &Segment{Tid: r.Tid, Start: r.Start}, ts: s, te: e, chunks: ix.Query(r.Tid, s, e), exact: exact[r.Tid]}
			prevEnd[t] = math.MaxInt64
			if s == r.Start {
				prevEnd[t] = pe // records that start after the previous region belong here
			}
			tasks = append(tasks, t)
			s = e
		}
		last[r.Tid] = r.End
	}
	bf.proveTasks(tasks)
	err := runTasks(ctx, tasks, threads, func(w *worker, t *task) error {
		w.attach(bf)
		tid, ts, te, pe, lim := int32(t.seg.Tid), t.ts, t.te, prevEnd[t], t.proof.limit()
		pend := map[string]mateRec{}
		var key []byte
		var bl, ov, own []span
		stop := false
		cb := func(rec []byte, voff uint64) bool {
			if rt := int32(le32(rec)); rt != tid {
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
			a := cmpRead{pos: pos, flag: le16(rec[14:]), mapq: rec[9], rec: rec, cig: cig}
			ev := evalPolicy(&a, f)
			owner := (pos >= ts || pos >= pe) && meets(t.exact, pos, recordEnd(rec, pos))
			own = own[:0]
			if ev.mask == 0 {
				var qual []byte
				if f.MinBaseQ > 0 {
					qual = recQual(rec)
				}
				var x int64
				bl, x = appendBlocks(bl[:0], pos, cig, f.CountDel, qual, f.MinBaseQ)
				if x-ts > lim {
					t.proof.reaches(voff)
				}
				ov = ov[:0]
				if f.NoOverlap && a.flag&fPaired != 0 && a.flag&(fSecondary|fSupp) == 0 && (spanEnd(bl) > ts || f.OverlapFirst && x > ts) {
					key = mateKey(key[:0], rec, bf.MultiRG)
					mpos, side := int64(int32(le32(rec[24:]))), a.flag&(fRead1|fRead2)
					if mr, ok := pend[string(key)]; ok && mr.readEnd != side && mr.mpos == pos && mr.pos == mpos {
						ov = overlapSpans(ov, mr.blocks, bl)
						delete(pend, string(key))
					} else if a.flag&fMateUnmap == 0 && int32(le32(rec[20:])) == tid && mpos >= pos && mpos < x {
						pend[string(key)] = mateRec{blocks: f.forMate(bl, pos, x), pos: pos, mpos: mpos, readEnd: side}
					}
				}
				own = spanSub(own, bl, ov)
			}
			if !owner {
				return true
			}
			d := makeDiffRec(rec, cig, useRG)
			d.mask = ev.mask
			d.bl = clipTo(nil, own, t.exact)
			d.bases = totalLen(d.bl)
			fn(rec, d)
			return true
		}
		w.rr.need = f.cramNeed() | cnName | cnMate | cnRG
		defer func() { w.rr.need = cnAll }()
		return w.rr.read(t.proof, &stop, func(beg, end uint64) error { return w.rr.scan(beg, end, cb) })
	}, bf)
	if err != nil {
		return err
	}
	return settleAll(tasks, bf)
}

// templateKey appends the name of the template, with its read group if
// several files' groups are to be told apart.
func templateKey(dst, rec []byte, useRG bool) []byte {
	if useRG {
		if rg, ok := auxString(auxData(rec), 'R', 'G'); ok {
			dst = append(dst, rg...)
		}
		dst = append(dst, 0)
	}
	return append(dst, rec[32:32+int(rec[8])-1]...)
}

func makeDiffRec(rec, cig []byte, useRG bool) *diffRec {
	d := &diffRec{key: string(templateKey(nil, rec, useRG)), flag: le16(rec[14:]), mapq: rec[9], tid: int(int32(le32(rec))), pos: int64(int32(le32(rec[4:]))),
		cigar: string(appendCigar(nil, cig))}
	switch {
	case d.flag&fRead1 != 0:
		d.end = 1
	case d.flag&fRead2 != 0:
		d.end = 2
	}
	return d
}

// signature covers what matters for the depth: template, end, kind,
// alignment, the verdict of the rule and the counted bases. ref is the
// reference in the numbering of file 1.
func (d *diffRec) signature(ref int) uint64 {
	var h maphash.Hash
	h.SetSeed(diffSeed)
	h.WriteString(d.key)
	var b [8]byte
	num := func(v int64) {
		binary.LittleEndian.PutUint64(b[:], uint64(v))
		h.Write(b[:])
	}
	h.WriteByte(d.end)
	num(int64(d.flag & (fSecondary | fSupp | fUnmapped | 16)))
	num(int64(ref))
	num(d.pos)
	h.WriteString(d.shape())
	num(int64(d.mask))
	for _, s := range d.bl {
		num(s.s)
		num(s.e)
	}
	return h.Sum64()
}

// checkReferences refuses files whose references differ under the compared
// regions and notes what else is different.
func (j *bamdiffJob) checkReferences() error {
	a, b := j.bf[0], j.bf[1]
	sa, sb := sqLines(a), sqLines(b)
	j.tid2 = map[int]int{}
	noM5 := 0
	for _, r := range j.regions {
		if _, ok := j.tid2[r.Tid]; ok {
			continue
		}
		x := sa[r.Tid]
		t, ok := b.RefID(x.Name)
		if !ok {
			return fmt.Errorf("参考不一致：BAM 2 没有参考序列 %s，不能逐位点比较", x.Name)
		}
		y := sb[t]
		if x.Length != y.Length {
			return fmt.Errorf("参考不一致：%s 的长度在两个文件中不同（%d 与 %d），多半是不同的参考版本，不能逐位点比较", x.Name, x.Length, y.Length)
		}
		if x.M5 != "" && y.M5 != "" && x.M5 != y.M5 {
			return fmt.Errorf("参考不一致：%s 的 M5 在两个文件中不同（%s 与 %s），序列不同，不能逐位点比较", x.Name, x.M5, y.M5)
		}
		if x.M5 == "" || y.M5 == "" {
			noM5++
		}
		j.tid2[r.Tid] = t
	}
	if noM5 > 0 {
		j.notes = append(j.notes, fmt.Sprintf("%d 条参考序列没有 M5，只核对了名称和长度", noM5))
	}
	var extra [2][]string
	for k, p := range [2][2]*BamFile{{a, b}, {b, a}} {
		for _, r := range p[0].Refs {
			if id, ok := p[1].RefID(r.Name); !ok || p[1].Refs[id].Len != r.Len {
				extra[k] = append(extra[k], r.Name)
			}
		}
	}
	for k, l := range extra {
		if len(l) > 0 {
			j.notes = append(j.notes, fmt.Sprintf("BAM %d 有 %d 条参考序列在另一文件中没有或长度不同（如 %s），reads 可能比对到那里", k+1, len(l), strings.Join(l[:min(3, len(l))], "、")))
		}
	}
	// read groups join the key when both files use the same ones
	ids := func(bf *BamFile) []string {
		var out []string
		for id := range readGroupSamples(bf) {
			out = append(out, id)
		}
		sort.Strings(out)
		return out
	}
	ra, rb := ids(a), ids(b)
	j.useRG = (len(ra) > 1 || len(rb) > 1) && slices.Equal(ra, rb)
	if (len(ra) > 1 || len(rb) > 1) && !j.useRG {
		j.notes = append(j.notes, "两个文件的读组编号不同，只按 read 名匹配；不同读组中重名的 reads 会列为多解")
	}
	return nil
}

// same reports the reference of a record in the numbering of file 1.
func (j *bamdiffJob) refIn1(k, tid int) int {
	if k == 0 || tid < 0 {
		return tid
	}
	if id, ok := j.bf[0].RefID(j.bf[1].Refs[tid].Name); ok {
		return id
	}
	return -2 - tid
}

func (j *bamdiffJob) regionsOf(k int) []Region {
	if k == 0 {
		return j.regions
	}
	out := make([]Region, len(j.regions))
	for i, r := range j.regions {
		out[i] = r
		out[i].Tid = j.tid2[r.Tid]
	}
	return out
}

type diffSummary struct {
	records  [2]int64 // that meet the regions
	same     int64    // records that are the same in both files
	bases    [2]int64
	rows     []diffRow
	silent   int64 // rows that count nothing in either file
	searched bool
}

const maxDiffRecords = 400_000_000

// matchReads finds the records that differ between the files and puts them
// into classes.
func (j *bamdiffJob) matchReads(ctx context.Context, threads int) (*diffSummary, error) {
	sum := &diffSummary{}
	// 1. signatures of all records; equal ones cancel out
	var sigs [2][]uint64
	for k := range j.bf {
		var mu sync.Mutex
		err := eachRecord(ctx, j.bf[k], j.regionsOf(k), &j.f[k], j.useRG, threads, func(_ []byte, d *diffRec) {
			h := d.signature(j.refIn1(k, d.tid))
			mu.Lock()
			sigs[k] = append(sigs[k], h)
			sum.bases[k] += d.bases
			mu.Unlock()
		})
		if err != nil {
			return nil, fmt.Errorf("%s: %w", j.bf[k].Name, err)
		}
		if len(sigs[k]) > maxDiffRecords {
			return nil, errors.New("比较区域内的记录太多，请缩小区域")
		}
		sum.records[k] = int64(len(sigs[k]))
	}
	slices.Sort(sigs[0])
	slices.Sort(sigs[1])
	odd := map[uint64]bool{}
	for a, b := sigs[0], sigs[1]; len(a) > 0 || len(b) > 0; {
		var h uint64
		switch {
		case len(b) == 0 || len(a) > 0 && a[0] < b[0]:
			h = a[0]
		default:
			h = b[0]
		}
		na, nb := 0, 0
		for na < len(a) && a[na] == h {
			na++
		}
		for nb < len(b) && b[nb] == h {
			nb++
		}
		if na != nb {
			odd[h] = true
		} else {
			sum.same += int64(na)
		}
		a, b = a[na:], b[nb:]
	}
	sigs = [2][]uint64{}
	if len(odd) == 0 {
		return sum, nil
	}
	// 2. the records that are left, by template and end
	type readID struct {
		key string
		end uint8
	}
	left := map[readID]*[2][]*diffRec{}
	for k := range j.bf {
		var mu sync.Mutex
		err := eachRecord(ctx, j.bf[k], j.regionsOf(k), &j.f[k], j.useRG, threads, func(_ []byte, d *diffRec) {
			h := d.signature(j.refIn1(k, d.tid))
			if !odd[h] {
				return
			}
			d.hash = h
			mu.Lock()
			defer mu.Unlock()
			id := readID{d.key, d.end}
			if left[id] == nil {
				left[id] = &[2][]*diffRec{}
			}
			left[id][k] = append(left[id][k], d)
		})
		if err != nil {
			return nil, fmt.Errorf("%s: %w", j.bf[k].Name, err)
		}
	}
	ids := make([]readID, 0, len(left))
	for id, l := range left {
		for k := range l { // tasks finish in any order
			slices.SortFunc(l[k], func(a, b *diffRec) int {
				return cmp.Or(cmp.Compare(a.tid, b.tid), cmp.Compare(a.pos, b.pos), cmp.Compare(a.flag, b.flag), cmp.Compare(a.cigar, b.cigar), cmp.Compare(a.mask, b.mask))
			})
		}
		ids = append(ids, id)
	}
	slices.SortFunc(ids, func(a, b readID) int { return cmp.Or(cmp.Compare(a.key, b.key), cmp.Compare(a.end, b.end)) })
	add := func(class int, a, b *diffRec, note string) {
		d := diffRow{class: class, r: [2]*diffRec{a, b}, note: note}
		if d.bases(0) == 0 && d.bases(1) == 0 {
			sum.silent++
			return
		}
		sum.rows = append(sum.rows, d)
	}
	sameAln := func(a, b *diffRec) bool {
		return a.pos == b.pos && a.strand() == b.strand() && a.shape() == b.shape() && a.flag&fUnmapped == b.flag&fUnmapped && j.refIn1(0, a.tid) == j.refIn1(1, b.tid)
	}
	// 3. equal alignments first: the rule or the mate makes the difference
	lone := map[readID]*[2][]*diffRec{}
	wanted := map[string]bool{}
	for _, id := range ids {
		l := left[id]
		for pass := 0; pass < 2; pass++ { // the same kind of record first
			for x := 0; x < len(l[0]); x++ {
				a := l[0][x]
				y := slices.IndexFunc(l[1], func(b *diffRec) bool { return sameAln(a, b) && (pass == 1 || a.kind() == b.kind()) })
				if y < 0 {
					continue
				}
				b := l[1][y]
				l[0], l[1] = slices.Delete(l[0], x, x+1), slices.Delete(l[1], y, y+1)
				x--
				switch {
				case a.mask != b.mask && (a.mask == 0 || b.mask == 0):
					add(dcFilter, a, b, "")
				case a.mask != 0:
					sum.silent++ // left out by both rules
				case !spansEqual(a.bl, b.bl):
					add(dcMate, a, b, "")
				default:
					sum.same++
				}
			}
		}
		if len(l[0])+len(l[1]) == 0 {
			continue
		}
		lone[id] = l
		var p [2]int
		for k := range l {
			for _, d := range l[k] {
				if d.primary() {
					p[k]++
				}
			}
		}
		if p[0] != p[1] {
			wanted[id.key] = true // one side is not in the regions: look for it
		}
	}
	// 4. reads whose other alignment is not in the regions, anywhere
	else1 := map[readID]*[2][]*diffRec{}
	if j.search != "region" && len(wanted) > 0 {
		sum.searched = true
		names := map[string]bool{} // read names, to skip most records quickly
		for k := range wanted {
			names[k[strings.IndexByte(k, 0)+1:]] = true
		}
		for k, bf := range j.bf {
			need := false
			for _, l := range lone {
				need = need || len(l[1-k]) > 0
			}
			if !need {
				continue
			}
			exact := map[int][]Region{}
			for _, r := range mergeRegions(j.regionsOf(k)) {
				exact[r.Tid] = append(exact[r.Tid], r)
			}
			err := bf.parallelScan(ctx, bf.FirstVoff, threads, nil, func(rec []byte, _, _ uint64) bool {
				if le16(rec[14:])&(fSecondary|fSupp) != 0 || !names[string(rec[32:32+int(rec[8])-1])] {
					return true
				}
				cig, ok := recordCigar(rec)
				if !ok {
					cig = nil
				}
				d := makeDiffRec(rec, cig, j.useRG)
				if !wanted[d.key] || d.tid >= 0 && d.flag&fUnmapped == 0 && meets(exact[d.tid], d.pos, recordEnd(rec, d.pos)) {
					return true
				}
				d.out = true
				id := readID{d.key, d.end}
				if else1[id] == nil {
					else1[id] = &[2][]*diffRec{}
				}
				else1[id][k] = append(else1[id][k], d)
				return true
			})
			if err != nil {
				return nil, fmt.Errorf("%s: %w", bf.Name, err)
			}
		}
	}
	// 5. what is left: moved, realigned, or without a counterpart
	for _, id := range ids {
		l := lone[id]
		if l == nil {
			continue
		}
		j.classify(l, else1[id], sum.searched, add)
	}
	slices.SortStableFunc(sum.rows, func(a, b diffRow) int {
		pos := func(d *diffRow) (int, int64) {
			for k, r := range d.r {
				if r != nil && !r.out {
					return j.refIn1(k, r.tid), r.pos
				}
			}
			return 1 << 30, 0
		}
		ta, pa := pos(&a)
		tb, pb := pos(&b)
		return cmp.Or(cmp.Compare(a.class, b.class), cmp.Compare(ta, tb), cmp.Compare(pa, pb))
	})
	return sum, nil
}

// pairClass is the class of one record in each file with other alignments.
func (j *bamdiffJob) pairClass(a, b *diffRec) (int, string) {
	switch {
	case a.flag&fUnmapped != 0 && b.flag&fUnmapped == 0:
		return dcUnmapped1, ""
	case b.flag&fUnmapped != 0 && a.flag&fUnmapped == 0:
		return dcUnmapped2, ""
	case j.refIn1(0, a.tid) == j.refIn1(1, b.tid) && a.pos == b.pos && a.strand() == b.strand():
		return dcRealigned, ""
	}
	return dcMoved, ""
}

func (j *bamdiffJob) classify(l, elsewhere *[2][]*diffRec, searched bool, add func(int, *diffRec, *diffRec, string)) {
	split := func(rs []*diffRec, kind string) (out []*diffRec) {
		for _, r := range rs {
			if r.kind() == kind {
				out = append(out, r)
			}
		}
		return
	}
	put := func(k, class int, r *diffRec, note string) {
		if k == 0 {
			add(class, r, nil, note)
		} else {
			add(class, nil, r, note)
		}
	}
	p := [2][]*diffRec{split(l[0], "primary"), split(l[1], "primary")}
	var far [2][]*diffRec
	if elsewhere != nil {
		far = *elsewhere
	}
	switch {
	case len(p[0]) == 1 && len(p[1]) == 1:
		c, note := j.pairClass(p[0][0], p[1][0])
		add(c, p[0][0], p[1][0], note)
	case len(p[0]) > 1 || len(p[1]) > 1:
		n := fmt.Sprintf("同名同端的主比对: BAM 1 有 %d 条，BAM 2 有 %d 条", len(p[0])+len(far[0]), len(p[1])+len(far[1]))
		for k := range p {
			for _, r := range p[k] {
				put(k, dcAmbiguous, r, n)
			}
		}
	default:
		for k := range p {
			for _, r := range p[k] { // at most one, and none in the other file's regions
				o := far[1-k]
				switch {
				case len(o) == 1 && k == 0:
					c, _ := j.pairClass(r, o[0])
					add(c, r, o[0], "另一位置在比较区域之外")
				case len(o) == 1:
					c, _ := j.pairClass(o[0], r)
					add(c, o[0], r, "另一位置在比较区域之外")
				case len(o) > 1:
					put(k, dcAmbiguous, r, fmt.Sprintf("另一文件中有 %d 条同名同端的主比对", len(o)))
				case !searched:
					put(k, dcElsewhere, r, "")
				default:
					put(k, dcOnly1+k, r, "")
				}
			}
		}
	}
	for _, kind := range []string{"supplementary", "secondary"} {
		s := [2][]*diffRec{split(l[0], kind), split(l[1], kind)}
		if len(s[0]) == 1 && len(s[1]) == 1 {
			c, note := j.pairClass(s[0][0], s[1][0])
			add(c, s[0][0], s[1][0], note)
			continue
		}
		// several: match those that overlap on the reference and only each other
		if len(s[0]) > 0 && len(s[1]) > 0 {
			hit := func(a, b *diffRec) bool {
				return j.refIn1(0, a.tid) == j.refIn1(1, b.tid) && a.strand() == b.strand() && a.pos < b.readEnd() && b.pos < a.readEnd()
			}
			for x := 0; x < len(s[0]); x++ {
				a := s[0][x]
				var m []int
				for y, b := range s[1] {
					if hit(a, b) {
						m = append(m, y)
					}
				}
				if len(m) != 1 || slices.ContainsFunc(s[0], func(o *diffRec) bool { return o != a && hit(o, s[1][m[0]]) }) {
					continue
				}
				c, note := j.pairClass(a, s[1][m[0]])
				add(c, a, s[1][m[0]], note)
				s[0], s[1] = slices.Delete(s[0], x, x+1), slices.Delete(s[1], m[0], m[0]+1)
				x--
			}
		}
		class, note := dcExtra, ""
		if len(s[0]) > 0 && len(s[1]) > 0 {
			class, note = dcAmbiguous, fmt.Sprintf("两个文件各有 %d 与 %d 条%s比对无法一一对应", len(s[0]), len(s[1]), map[string]string{"supplementary": "补充", "secondary": "次要"}[kind])
		}
		for k := range s {
			for _, r := range s[k] {
				put(k, class, r, note)
			}
		}
	}
}

type diffTotals struct {
	recs        int64
	bases       [2]int64
	plus, minus int64 // positions counted in file 1 only, in file 2 only, record by record
	perIv       map[int]*[2]int64
}

// run computes the comparison and writes the files.
func (j *bamdiffJob) run(ctx context.Context, dir string, threads int) (*CompareOpts, *diffSummary, []*diffTotals, []string, error) {
	fail := func(err error) (*CompareOpts, *diffSummary, []*diffTotals, []string, error) {
		return nil, nil, nil, nil, err
	}
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return fail(err)
	}
	// depth: the engine's result types are shared with compare
	o := &CompareOpts{File: j.bf[0], Regions: j.regions, Thresholds: j.thr, Threads: threads}
	nT := len(j.thr)
	o.Union = cmpTotals{Lost: make([]int64, nT), Gained: make([]int64, nT)}
	o.Rows = cmpTotals{Lost: make([]int64, nT), Gained: make([]int64, nT)}
	for _, r := range mergeRegions(j.regions) {
		o.Union.N++
		o.Union.Length += r.End - r.Start
	}
	for i, r := range j.regions {
		o.Intervals = append(o.Intervals, &cmpInterval{ID: i + 1, Name: r.Name, Region: i + 1, Tid: r.Tid, Start: r.Start, End: r.End,
			lost: make([]int64, nT), gained: make([]int64, nT)})
	}
	ivx := newIntervalIndex(o.Intervals)
	gz := j.gzip == "yes" || j.gzip != "no" && o.Union.Length > bigRegions
	var outputs []string
	var closers []func() error
	closeAll := func() (err error) {
		for _, c := range closers {
			if e := c(); err == nil {
				err = e
			}
		}
		closers = nil
		return
	}
	defer closeAll()
	open := func(name string, big bool) (*bufio.Writer, error) {
		p := filepath.Join(dir, name)
		if big && gz {
			p += ".gz"
		}
		w, cl, err := createOut(p, !(big && gz), threads)
		if err != nil {
			return nil, err
		}
		hw := newHashWriter(w)
		setDigest(p, hw)
		bw := bufio.NewWriterSize(hw, 1<<18)
		closers = append(closers, func() error {
			err := bw.Flush()
			if e := cl(); err == nil {
				err = e
			}
			return err
		})
		outputs = append(outputs, p)
		return bw, nil
	}
	var tr [3]*bufio.Writer
	for k, n := range [3]string{"depth_1", "depth_2", "delta"} {
		w, err := open(n+".bedGraph", true)
		if err != nil {
			return fail(err)
		}
		label := map[int]string{0: "1: " + j.shown[0], 1: "2: " + j.shown[1], 2: "1 - 2"}[k]
		fmt.Fprintf(w, "track type=bedGraph name=\"%s\" description=\"%s bamdiff %s (0-based, half-open)\"\n", strings.ReplaceAll(label, "\"", "'"), headerTool, n)
		tr[k] = w
	}
	o.FlipAll = !gz
	flipOut := &CompareOpts{File: j.bf[0], Thresholds: j.thr, Threads: threads}
	files, err := openFlips(flipOut, dir, gz, j.annot)
	if err != nil {
		return fail(err)
	}
	for _, f := range files {
		closers = append(closers, f.close)
		outputs = append(outputs, f.path)
	}
	flips := flipMerger{out: flipOut.FlipOut, open: make([]flipRun, nT)}
	type part struct {
		tid   int
		runs  [3][]trackRun
		flips [][]flipRun
		ivs   []ivPart
		uni   ivPart
	}
	stats := func(a, b []int32) (p ivPart) {
		p.lost, p.gained = make([]int64, nT), make([]int64, nT)
		n := int64(len(a))
		sa, sb := depStat(a), depStat(b)
		p.sumA, p.covA, p.maxA = sa.sum, n-int64(sa.zeros), sa.mx
		p.sumB, p.covB, p.maxB = sb.sum, n-int64(sb.zeros), sb.mx
		for k, T := range j.thr {
			if int64(T) <= math.MaxInt32 {
				p.lost[k], p.gained[k] = crossings(a, b, int32(T))
			}
		}
		return
	}
	var openRun [3]struct {
		ok  bool
		tid int
		trackRun
	}
	var line []byte
	flushRun := func(k int) {
		if r := &openRun[k]; r.ok {
			line = append(line[:0], j.bf[0].Refs[r.tid].Name...)
			line = append(appendInts(line, r.start, r.end, int64(r.val)), '\n')
			tr[k].Write(line)
			r.ok = false
		}
	}
	addPart := func(t *cmpTotals, p *ivPart) {
		t.SumA += p.sumA
		t.SumB += p.sumB
		t.CovA += p.covA
		t.CovB += p.covB
		for k := range p.lost {
			t.Lost[k] += p.lost[k]
			t.Gained[k] += p.gained[k]
		}
	}
	_, err = multiDepth(ctx, []depthSource{{bf: j.bf[0], fs: j.f[:1]}, {bf: j.bf[1], fs: j.f[1:], tid: j.tid2}}, j.regions, threads, nil, func(p *depthPiece) any {
		out := &part{tid: p.Tid, flips: make([][]flipRun, nT)}
		a, b := p.D[0], p.D[1]
		delta := make([]int32, p.N)
		subtract(delta, a, b)
		for k, d := range [3][]int32{a, b, delta} {
			runs(d, func(i, e int, v int32) {
				out.runs[k] = append(out.runs[k], trackRun{p.Start + int64(i), p.Start + int64(e), v})
			})
		}
		for k, T := range j.thr {
			out.flips[k] = appendFlips(nil, a, b, uint32(min(T, math.MaxInt32)), p.Tid, p.Start, o.FlipAll)
		}
		out.uni = stats(a, b)
		ivx.each(p.Tid, p.Start, p.Start+int64(p.N), func(iv *cmpInterval) {
			s, e := max(iv.Start-p.Start, 0), min(iv.End-p.Start, int64(p.N))
			q := stats(a[s:e], b[s:e])
			q.iv = iv
			out.ivs = append(out.ivs, q)
		})
		return out
	}, func(v any) error {
		p := v.(*part)
		for k := range p.runs {
			for _, r := range p.runs[k] {
				q := &openRun[k]
				if q.ok && q.tid == p.tid && q.end == r.start && q.val == r.val {
					q.end = r.end
					continue
				}
				flushRun(k)
				q.ok, q.tid, q.trackRun = true, p.tid, r
			}
		}
		for k := range p.flips {
			for i := range p.flips[k] {
				if err := flips.add(k, &p.flips[k][i]); err != nil {
					return err
				}
			}
		}
		addPart(&o.Union, &p.uni)
		for i := range p.ivs {
			q := &p.ivs[i]
			iv := q.iv
			iv.sumA += q.sumA
			iv.sumB += q.sumB
			iv.covA += q.covA
			iv.covB += q.covB
			iv.maxA, iv.maxB = max(iv.maxA, q.maxA), max(iv.maxB, q.maxB)
			for k := range q.lost {
				iv.lost[k] += q.lost[k]
				iv.gained[k] += q.gained[k]
			}
		}
		return nil
	})
	if err == nil {
		err = flips.flush()
	}
	if err != nil {
		return fail(err)
	}
	for k := range tr {
		flushRun(k)
	}
	for _, iv := range o.Intervals {
		o.Rows.addInterval(iv)
	}
	// reads
	sum, err := j.matchReads(ctx, threads)
	if err != nil {
		return fail(err)
	}
	if d1, d2 := int64(o.Union.SumA)-int64(o.Union.SumB), sum.bases[0]-sum.bases[1]; d1 != d2 || sum.bases[0] != int64(o.Union.SumA) {
		return fail(fmt.Errorf("内部核对失败：逐位点深度差 %d 与逐条记录之差 %d 不符，请报告此问题", d1, d2))
	}
	tot := make([]*diffTotals, nDiffClasses)
	for c := range tot {
		tot[c] = &diffTotals{perIv: map[int]*[2]int64{}}
	}
	var left int64
	for i := range sum.rows {
		d := &sum.rows[i]
		t := tot[d.class]
		t.recs++
		var bl [2][]span
		for k, r := range d.r {
			if r == nil {
				continue
			}
			t.bases[k] += r.bases
			bl[k] = r.bl
			if len(r.bl) == 0 {
				continue
			}
			tid := j.refIn1(k, r.tid)
			ivx.each(tid, r.bl[0].s, spanEnd(r.bl), func(iv *cmpInterval) {
				if n := clippedLen(r.bl, iv.Start, iv.End); n > 0 {
					if t.perIv[iv.ID] == nil {
						t.perIv[iv.ID] = &[2]int64{}
					}
					t.perIv[iv.ID][k] += n
				}
			})
		}
		if d.r[0] != nil && d.r[1] != nil && j.refIn1(0, d.r[0].tid) == j.refIn1(1, d.r[1].tid) {
			t.plus += totalLen(spanSub(nil, bl[0], bl[1]))
			t.minus += totalLen(spanSub(nil, bl[1], bl[0]))
		} else {
			t.plus += d.bases(0)
			t.minus += d.bases(1)
		}
		left += d.bases(0) - d.bases(1)
	}
	if left != sum.bases[0]-sum.bases[1] {
		return fail(fmt.Errorf("内部核对失败：各类之和 %d 与深度差 %d 不符，请报告此问题", left, sum.bases[0]-sum.bases[1]))
	}
	late := outputs
	outputs = nil
	for _, x := range []struct {
		name string
		fn   func(w *bufio.Writer)
	}{{"intervals.tsv", func(w *bufio.Writer) { j.writeIntervals(w, o, tot) }}, {"classes.tsv", func(w *bufio.Writer) { j.writeClasses(w, sum, tot) }}, {"reads.tsv", func(w *bufio.Writer) { j.writeReads(w, sum, ivx) }}} {
		w, err := open(x.name, false)
		if err != nil {
			return fail(err)
		}
		x.fn(w)
	}
	outputs = append(outputs, late...)
	return o, sum, tot, outputs, closeAll()
}

func (j *bamdiffJob) writeIntervals(w *bufio.Writer, o *CompareOpts, tot []*diffTotals) {
	fmt.Fprintf(w, "# 1: %s (%s)\n# 2: %s (%s)\n", j.shown[0], policyText(j.rule[0], "en"), j.shown[1], policyText(j.rule[1], "en"))
	fmt.Fprintln(w, "# the class columns are read-bases of file 1 minus file 2 from records of that class; they add up to delta_sum")
	fmt.Fprint(w, "#id\tname\tchrom\tstart\tend\tlength\tsum_1\tsum_2\tdelta_sum\tmean_1\tmean_2\tcov1_1(%)\tcov1_2(%)\tmax_1\tmax_2")
	for _, T := range j.thr {
		fmt.Fprintf(w, "\tlost_%d\tgained_%d", T, T)
	}
	for _, n := range diffNames {
		fmt.Fprintf(w, "\t%s", n)
	}
	fmt.Fprintln(w)
	for _, iv := range o.Intervals {
		L := float64(iv.End - iv.Start)
		fmt.Fprintf(w, "%d\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%.2f\t%.2f\t%d\t%d", iv.ID, tsvSafe(iv.Name), j.bf[0].Refs[iv.Tid].Name, iv.Start, iv.End, iv.End-iv.Start,
			iv.sumA, iv.sumB, int64(iv.sumA)-int64(iv.sumB), f3(float64(iv.sumA)/L), f3(float64(iv.sumB)/L), 100*float64(iv.covA)/L, 100*float64(iv.covB)/L, iv.maxA, iv.maxB)
		for k := range j.thr {
			fmt.Fprintf(w, "\t%d\t%d", iv.lost[k], iv.gained[k])
		}
		for _, t := range tot {
			var d int64
			if x := t.perIv[iv.ID]; x != nil {
				d = x[0] - x[1]
			}
			fmt.Fprintf(w, "\t%d", d)
		}
		fmt.Fprintln(w)
	}
}

func (j *bamdiffJob) writeClasses(w *bufio.Writer, sum *diffSummary, tot []*diffTotals) {
	fmt.Fprintf(w, "# records that meet the regions: %d in file 1, %d in file 2; %d are the same in both (alignment, verdict of the rule, counted bases); %d differ but count nothing in either file\n",
		sum.records[0], sum.records[1], sum.same, sum.silent)
	fmt.Fprintln(w, "# bases_1/bases_2: read-bases the records of a class add in the regions; plus/minus: positions counted in file 1 only / in file 2 only")
	fmt.Fprintln(w, "#class\trecords\tbases_1\tbases_2\tdelta\tplus\tminus")
	for c, t := range tot {
		fmt.Fprintf(w, "%s\t%d\t%d\t%d\t%d\t%d\t%d\n", diffNames[c], t.recs, t.bases[0], t.bases[1], t.bases[0]-t.bases[1], t.plus, t.minus)
	}
}

func (j *bamdiffJob) writeReads(w *bufio.Writer, sum *diffSummary, ivx *intervalIndex) {
	fmt.Fprintln(w, "# one row per record that counts different bases in the two files; loci are 1-based inclusive (IGV), status: pass or the conditions of the rule that fail")
	fmt.Fprintln(w, "#class\tread_group\tqname\tread_end\ttype\tlocus_1\tstrand_1\tcigar_1\tmapq_1\tflag_1\tstatus_1\tbases_1\tlocus_2\tstrand_2\tcigar_2\tmapq_2\tflag_2\tstatus_2\tbases_2\tdelta\tshift\tinterval_ids\tnote")
	for i := range sum.rows {
		d := &sum.rows[i]
		any := d.r[0]
		if any == nil {
			any = d.r[1]
		}
		rg, name := "-", any.key
		if j.useRG {
			rg, name, _ = strings.Cut(any.key, "\x00")
		}
		fmt.Fprintf(w, "%s\t%s\t%s\t%d\t%s", diffNames[d.class], tsvSafe(rg), name, any.end, any.kind())
		var ids []int
		for k, r := range d.r {
			if r == nil {
				fmt.Fprint(w, "\t-\t-\t-\t-\t-\t-\t0")
				continue
			}
			loc := "unmapped"
			if r.flag&fUnmapped == 0 && r.tid >= 0 {
				loc = fmt.Sprintf("%s:%d-%d", j.bf[k].Refs[r.tid].Name, r.pos+1, r.readEnd())
			}
			st := "pass"
			switch {
			case r.out:
				st = "outside"
			case r.mask != 0:
				st = reasonString(r.mask)
			}
			fmt.Fprintf(w, "\t%s\t%c\t%s\t%d\t%d\t%s\t%d", loc, r.strand(), r.cigar, r.mapq, r.flag, st, r.bases)
			if len(r.bl) > 0 {
				ivx.each(j.refIn1(k, r.tid), r.bl[0].s, spanEnd(r.bl), func(iv *cmpInterval) {
					if clippedLen(r.bl, iv.Start, iv.End) > 0 && !slices.Contains(ids, iv.ID) {
						ids = append(ids, iv.ID)
					}
				})
			}
		}
		shift := "."
		if a, b := d.r[0], d.r[1]; a != nil && b != nil && a.flag&fUnmapped == 0 && b.flag&fUnmapped == 0 && j.refIn1(0, a.tid) == j.refIn1(1, b.tid) {
			shift = strconv.FormatInt(b.pos-a.pos, 10)
		}
		sort.Ints(ids)
		il := "-"
		if len(ids) > 20 {
			il = fmt.Sprintf("%d..%d(%d)", ids[0], ids[len(ids)-1], len(ids))
		} else if len(ids) > 0 {
			var s []string
			for _, x := range ids {
				s = append(s, strconv.Itoa(x))
			}
			il = strings.Join(s, ",")
		}
		fmt.Fprintf(w, "\t%d\t%s\t%s\t%s\n", d.bases(0)-d.bases(1), shift, il, tsvSafe(d.note))
	}
}

func (j *bamdiffJob) manifest(o *CompareOpts, sum *diffSummary, tot []*diffTotals, threads int) *Manifest {
	m := newManifest("bamdiff", j.argv)
	for k, bf := range j.bf {
		m.addInput(bf)
		in := &m.Inputs[k]
		in.Path, in.Identity = j.shown[k], "light"
		if j.identity == "file" {
			in.Identity = "file"
			if s, _, err := fileSHA256(bf.Path); err == nil {
				in.FileSHA256 = s
			}
		}
	}
	m.Policies = map[string]Policy{"1": j.rule[0], "2": j.rule[1]}
	var tids []int
	for i, r := range j.regions {
		m.Regions = append(m.Regions, regionInfo(j.bf[0], r, i+1))
		tids = append(tids, r.Tid)
	}
	m.useSeqs(j.bf[0], tids)
	m.Params = map[string]any{"mode": "bamdiff", "thresholds": j.thr, "search": j.search, "bed": j.bedPath, "read_groups_matched": j.useRG}
	if len(j.notes) > 0 {
		m.Params["notes"] = j.notes
	}
	if j.annotPath != "" {
		m.addAnnotation(j.annotPath)
	}
	if j.replayOf != "" {
		m.Params["replay_of"] = j.replayOf
	}
	m.Presentation = map[string]any{"gzip": j.gzip, "zlevel": bgzfLevel, "threads": threads}
	m.Definitions = map[string]string{
		"delta":   "Δ(x) = D_1(x) − D_2(x)：同一参考上两个 BAM 的逐位点深度差",
		"match":   "记录按读组（两个文件读组相同且多于一个时）、read 名、read 端别匹配；比对相同（参考、起点、链、CIGAR）的记录先配对，其余主比对一一对应",
		"classes": "moved 起点、链或参考不同；realigned 起点和链相同而 CIGAR 不同；filter_changed 比对相同但只有一边通过规则；mate_changed 比对和规则结果都相同，因配对另一端的变化而计入不同；extra_alignment 只有一边有的补充/次要比对；unmapped_in_k 在文件 k 中未比对；only_in_k 只有文件 k 有此 read；not_in_region 另一文件的比较区域内没有而未做全文件查找；ambiguous 同名同端有多条候选，无法唯一匹配",
		"closure": "各类 bases_1 − bases_2 之和 = 并集上的 delta_sum（运行时核对）",
	}
	L := float64(max(o.Union.Length, 1))
	sm := map[string]any{"union_length": o.Union.Length, "sum_1": o.Union.SumA, "sum_2": o.Union.SumB, "delta_sum": int64(o.Union.SumA) - int64(o.Union.SumB),
		"mean_1": round3(float64(o.Union.SumA) / L), "mean_2": round3(float64(o.Union.SumB) / L), "records_same": sum.same, "records_1": sum.records[0], "records_2": sum.records[1]}
	for k, T := range j.thr {
		sm[fmt.Sprintf("lost_%d", T)], sm[fmt.Sprintf("gained_%d", T)] = o.Union.Lost[k], o.Union.Gained[k]
	}
	cl := map[string]any{}
	for c, t := range tot {
		if t.recs > 0 {
			cl[diffNames[c]] = map[string]any{"records": t.recs, "delta": t.bases[0] - t.bases[1]}
		}
	}
	sm["classes"] = cl
	m.Summary = sm
	return m
}

func (j *bamdiffJob) main(ctx context.Context, dir string, threads int) int {
	t0 := time.Now()
	fail := func(code int, err error) int {
		printError(err)
		return code
	}
	if err := j.checkReferences(); err != nil {
		return fail(2, err)
	}
	o, sum, tot, outputs, err := j.run(ctx, dir, threads)
	if err != nil {
		return fail(1, err)
	}
	m := j.manifest(o, sum, tot, threads)
	add := func(paths []string, kind string) error {
		for _, p := range paths {
			if err := m.addOutput(p, kind); err != nil {
				return err
			}
			rel, _ := filepath.Rel(dir, p)
			m.Outputs[len(m.Outputs)-1].File = rel
		}
		return nil
	}
	if err := add(outputs, "numeric"); err != nil {
		return fail(1, err)
	}
	if j.fig.on() {
		files, err := j.figures(ctx, o, sum, dir, threads)
		if err == nil {
			err = add(files, "figure")
		}
		if err != nil {
			return fail(1, err)
		}
		for _, p := range files {
			fmt.Fprintln(os.Stderr, "图:", p)
		}
		m.Presentation["figure"] = j.fig.params()
	}
	if err := m.write(filepath.Join(dir, "manifest.json")); err != nil {
		return fail(1, err)
	}
	for _, n := range j.notes {
		fmt.Fprintln(os.Stderr, "注意:", n)
	}
	u := &o.Union
	fmt.Fprintf(os.Stderr, "BAM 1: %d read-bases；BAM 2: %d read-bases；差 %d（并集 %d bp）\n", u.SumA, u.SumB, int64(u.SumA)-int64(u.SumB), u.Length)
	for k, T := range j.thr {
		fmt.Fprintf(os.Stderr, "阈值 %d×: %d 个碱基 BAM 1 达标而 BAM 2 不达标，%d 个相反\n", T, u.Lost[k], u.Gained[k])
	}
	fmt.Fprintf(os.Stderr, "区域内记录 %d / %d 条，%d 条在两个文件中相同；计入碱基不同的记录 %d 条\n", sum.records[0], sum.records[1], sum.same, len(sum.rows))
	for c, t := range tot {
		if t.recs > 0 {
			fmt.Fprintf(os.Stderr, "    %-16s %8d 条  BAM 1 %d，BAM 2 %d，差 %d  %s\n", diffNames[c], t.recs, t.bases[0], t.bases[1], t.bases[0]-t.bases[1], diffZh[c])
		}
	}
	fmt.Fprintf(os.Stderr, "输出目录: %s（清单 manifest.json）\n完成，用时 %.2fs（%d 线程）\n", dir, time.Since(t0).Seconds(), threads)
	return 0
}

// figures draws the regions with the most changes: depth of both files,
// what only one of them counts at a position, threshold intervals, genes.
func (j *bamdiffJob) figures(ctx context.Context, o *CompareOpts, sum *diffSummary, dir string, threads int) ([]string, error) {
	idx := topRegions(o, len(o.Regions))
	if j.fig.max > 0 && len(idx) > j.fig.max {
		idx = topRegions(o, j.fig.max)
		fmt.Fprintf(os.Stderr, "提示: 共 %d 个区域，只画变化最大的 %d 个（-figmax 可调整）\n", len(o.Regions), len(idx))
	}
	var out []string
	for _, i := range idx {
		r := o.Regions[i]
		bin := j.fig.bin
		if bin <= 0 {
			bin = niceBinGo(float64(r.End-r.Start) / plotWidth(j.fig.width))
		}
		if n := (r.End - r.Start) / bin; n > maxFigBins {
			return nil, fmt.Errorf("分箱太小：会有 %d 个分箱（最多 %d），请加大 -figbin", n, maxFigBins)
		}
		d := &figData{chrom: j.bf[0].Refs[r.Tid].Name, r: r, bin: bin, thr: j.thr, flips: make([][]flipRun, len(j.thr)), two: true}
		b0 := r.Start / bin
		for x := b0; x*bin < r.End; x++ {
			d.bins = append(d.bins, figBin{s: max(x*bin, r.Start), e: min((x+1)*bin, r.End), lost: make([]int64, len(j.thr)), gained: make([]int64, len(j.thr))})
		}
		type part struct {
			start int64
			bins  []figBin
			flips [][]flipRun
		}
		_, err := multiDepth(ctx, []depthSource{{bf: j.bf[0], fs: j.f[:1]}, {bf: j.bf[1], fs: j.f[1:], tid: j.tid2}}, []Region{r}, threads, nil, func(p *depthPiece) any {
			q := &part{start: p.Start, flips: make([][]flipRun, len(j.thr))}
			for i := 0; i < p.N; {
				e := int(min(((p.Start+int64(i))/bin+1)*bin-p.Start, int64(p.N)))
				b := figBin{s: p.Start + int64(i), e: p.Start + int64(e), sumA: depStat(p.D[0][i:e]).sum, sumB: depStat(p.D[1][i:e]).sum}
				for _, T := range j.thr {
					l, g := crossings(p.D[0][i:e], p.D[1][i:e], int32(min(T, math.MaxInt32)))
					b.lost, b.gained = append(b.lost, l), append(b.gained, g)
				}
				q.bins = append(q.bins, b)
				i = e
			}
			for k, T := range j.thr {
				q.flips[k] = appendFlips(nil, p.D[0], p.D[1], uint32(min(T, math.MaxInt32)), p.Tid, p.Start, true)
			}
			return q
		}, func(v any) error {
			q := v.(*part)
			for _, b := range q.bins {
				x := &d.bins[b.s/bin-b0]
				x.sumA += b.sumA
				x.sumB += b.sumB
				for k := range b.lost {
					x.lost[k] += b.lost[k]
					x.gained[k] += b.gained[k]
				}
			}
			for k := range d.flips {
				d.flips[k] = joinFlips(d.flips[k], q.flips[k])
			}
			return nil
		})
		if err != nil {
			return nil, err
		}
		// contributions, record by record
		addSpans := func(sp []span, plus bool) {
			for _, s := range sp {
				for a, e := max(s.s, r.Start), min(s.e, r.End); a < e; {
					b := &d.bins[a/bin-b0]
					n := min(e, b.e) - a
					if plus {
						b.aOnly += n
						d.tot.Plus += n
					} else {
						b.bOnly += n
						d.tot.Minus += n
					}
					a += n
				}
			}
		}
		why := map[string]*reasonRow{}
		for x := range sum.rows {
			w := &sum.rows[x]
			var bl [2][]span
			for k, q := range w.r {
				if q != nil && j.refIn1(k, q.tid) == r.Tid {
					bl[k] = q.bl
				}
			}
			p, q := spanSub(nil, bl[0], bl[1]), spanSub(nil, bl[1], bl[0])
			p0, m0 := d.tot.Plus, d.tot.Minus
			addSpans(p, true)
			addSpans(q, false)
			n := diffNames[w.class]
			if why[n] == nil {
				why[n] = &reasonRow{Kind: "class", Reasons: n}
			}
			why[n].Plus += d.tot.Plus - p0
			why[n].Minus += d.tot.Minus - m0
		}
		for _, n := range diffNames {
			if why[n] != nil {
				d.reasons = append(d.reasons, *why[n])
			}
		}
		for i := range d.bins {
			d.tot.SumA += d.bins[i].sumA
			d.tot.SumB += d.bins[i].sumB
		}
		d.tot.Length = r.End - r.Start
		if j.annot != nil {
			d.genes = j.annot.GenesIn(d.chrom, r.Start, r.End)
		}
		base := "figure"
		if len(o.Regions) > 1 {
			name := r.Name
			if name == "" || strings.Contains(name, ":") {
				name = fmt.Sprintf("%s_%d-%d", d.chrom, r.Start+1, r.End)
			}
			base = fmt.Sprintf("figure_%03d_%s", i+1, safeName(name))
		}
		for _, ext := range j.fig.list() {
			lang := j.fig.lang
			if ext == "pdf" {
				lang = "en"
			}
			d.names = [2]string{filepath.Base(j.shown[0]) + " · " + policyText(j.rule[0], lang), filepath.Base(j.shown[1]) + " · " + policyText(j.rule[1], lang)}
			p := filepath.Join(dir, base+"."+ext)
			if err := os.WriteFile(p, renderCompareFigure(d, j.annot, j.rule[0], j.rule[1], &j.fig, compareCaption(d, lang), ext), 0o644); err != nil {
				return nil, err
			}
			out = append(out, p)
		}
		p := filepath.Join(dir, base+".tsv")
		if err := writeFigTable(p, d); err != nil {
			return nil, err
		}
		out = append(out, p)
	}
	return out, nil
}

// ---------------------------------------------------------------- command line

func runBamdiff(args []string) int {
	fs := flag.NewFlagSet("bamdiff", flag.ExitOnError)
	in1 := fs.String("1", "", "第一个 BAM 或 CRAM（坐标排序）")
	in2 := fs.String("2", "", "第二个 BAM 或 CRAM：同一批 reads 用另一流程比对到同一参考")
	out := fs.String("o", "", "输出目录")
	fs.StringVar(out, "out", "", "同 -o")
	var regs multiFlag
	fs.Var(&regs, "R", "比较的区域，如 chr1:100,001-110,000（可多次或逗号分隔）")
	fs.Var(&regs, "region", "同 -R")
	bed := fs.String("b", "", "比较的区域 BED 文件（每行一个区间，保留名称和顺序）")
	gff := fs.String("g", "", "基因注释 GFF3/GTF/BED：标出所在基因，图中画基因轨道，-G 按它找基因")
	genes := fs.String("G", "", "按基因指定区域：基因名/ID，逗号分隔，或 @文件；需要 -g")
	feature := fs.String("f", "gene", "-G 取基因的哪一部分: gene | exon | CDS")
	polA := fs.String("A", "default", "计数规则（两个文件共用）：JSON 文件或简写，如 \"q=30,P\"")
	polB := fs.String("B", "", "第二个文件改用此规则（默认与 -A 相同）")
	thr := fs.String("T", "10", "覆盖阈值（可逗号分隔多个）")
	search := fs.String("search", "file", "在另一文件的比较区域内找不到的 reads: file = 扫描整个文件找到它们去了哪里 | region = 不找（快，列为 not_in_region）")
	gz := fs.String("gz", "auto", "逐位点文件是否 BGZF 压缩: auto（合计 >10 Mb 时）| yes | no")
	identity := fs.String("identity", "light", "清单记录的输入身份: light | file（再加两个文件的 SHA-256）")
	var fig figArgs
	fig.addFlags(fs)
	addRefFlag(fs)
	threads := addThreadsFlag(fs)
	addIndexFlag(fs)
	zlevel := addZLevelFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, `用法: depthtrace bamdiff -1 a.bam -2 b.bam (-R 区域 | -b 区域.bed | -G 基因 -g 注释) -o 目录 [-A 规则] [-T 20]

同一批 reads、同一参考、两种比对流程：先逐位点比较深度，再按读组、read 名、端别和比对信息匹配记录，
把每条计入碱基不同的记录归入一类：位置改变、CIGAR 改变、过滤结果不同、只在一个文件中、多解等；各类之和等于深度差。
参考序列的长度或 M5 不同时拒绝比较。
输出: intervals.tsv、classes.tsv、reads.tsv（两边的位置、CIGAR、MAPQ、规则结果）、depth_1 / depth_2 / delta.bedGraph、
     threshold_T.bed、manifest.json（可用 replay 复算）`)
		fs.PrintDefaults()
	}
	localize(fs, "bamdiff")
	files := parseArgs(fs, args)
	for _, p := range []*string{in1, in2} {
		if *p == "" && len(files) > 0 {
			*p, files = files[0], files[1:]
		}
	}
	fail := func(code int, err error) int {
		printError(err)
		return code
	}
	if *in1 == "" || *in2 == "" || *out == "" || len(files) > 0 {
		fs.Usage()
		return 2
	}
	if err := useThreads(threads); err != nil {
		return fail(2, err)
	}
	if err := setZLevel(*zlevel); err != nil {
		return fail(2, err)
	}
	if err := fig.check(); err != nil {
		return fail(2, err)
	}
	if !contains([]string{"file", "region"}, *search) || !contains([]string{"auto", "yes", "no"}, *gz) || !contains([]string{"light", "file"}, *identity) {
		return fail(2, errors.New("-search 只能是 file 或 region；-gz 只能是 auto、yes 或 no；-identity 只能是 light 或 file"))
	}
	j := &bamdiffJob{shown: [2]string{*in1, *in2}, bedPath: *bed, search: *search, gzip: *gz, identity: *identity, annotPath: *gff, fig: fig, argv: os.Args}
	if *polB == "" {
		*polB = *polA
	}
	for k, s := range []string{*polA, *polB} {
		r, err := parseRule(s)
		if err != nil {
			return fail(2, fmt.Errorf("规则 %q: %w", s, err))
		}
		r.P.Name = ""
		j.rule[k], j.f[k] = r.P, r.F
	}
	var err error
	if j.thr, err = parseThresholds(*thr); err != nil {
		return fail(2, err)
	}
	if *gff != "" {
		if j.annot, err = LoadAnnotation(*gff, nil); err != nil {
			return fail(1, fmt.Errorf("读取注释失败: %w", err))
		}
	}
	ctx, cancel := signalContext()
	defer cancel()
	if err := j.open(ctx, j.shown, *threads); err != nil {
		return fail(1, err)
	}
	defer j.close()
	if j.regions, err = (&compareArgs{regions: regs, bed: *bed, genes: *genes, feature: *feature}).regionList(j.bf[0], j.annot); err != nil {
		return fail(2, err)
	}
	if len(j.regions) == 0 {
		return fail(2, errors.New("需要用 -R、-b 或 -G 指定区域"))
	}
	return j.main(ctx, *out, *threads)
}

func (j *bamdiffJob) open(ctx context.Context, paths [2]string, threads int) error {
	files := openAhead(paths[:])
	defer files.stop()
	for k := range paths {
		bf, err := files.get(k)
		if err != nil {
			return fmt.Errorf("BAM %d: %w", k+1, err)
		}
		j.bf[k] = bf
		if err := ensureIndex(ctx, bf, threads, true); err != nil {
			return err
		}
	}
	return nil
}

func (j *bamdiffJob) close() {
	for _, bf := range j.bf {
		if bf != nil {
			bf.Close()
		}
	}
}

// bamdiffFromManifest rebuilds a comparison of two files for replay.
func bamdiffFromManifest(ctx context.Context, m *Manifest, an *Annotation, threads int) (*bamdiffJob, error) {
	if len(m.Inputs) != 2 {
		return nil, errors.New("清单中应有两个输入文件")
	}
	a, err := argsFromManifest(m)
	if err != nil {
		return nil, err
	}
	j := &bamdiffJob{annot: an, bedPath: a.bed, gzip: a.gzip, search: "file", identity: "light", shown: [2]string{m.Inputs[0].Path, m.Inputs[1].Path}}
	if v, ok := m.Params["search"].(string); ok {
		j.search = v
	}
	if a.identity == "file" {
		j.identity = "file"
	}
	bgzfLevel = *a.zlevel
	if m.Annotation != nil {
		j.annotPath = a.gff
	}
	for k, n := range []string{"1", "2"} {
		p, ok := m.Policies[n]
		if !ok {
			return nil, errors.New("清单中没有规则 1 和 2")
		}
		if j.f[k], err = p.Filter(); err != nil {
			return nil, err
		}
		j.rule[k] = p
	}
	if j.thr, err = parseThresholds(a.thr); err != nil {
		return nil, err
	}
	var paths [2]string
	for k, in := range m.Inputs {
		paths[k] = in.AbsPath
		if _, err := os.Stat(paths[k]); err != nil {
			paths[k] = in.Path
		}
	}
	if err := j.open(ctx, paths, threads); err != nil {
		return nil, err
	}
	j.regions, err = a.regionList(j.bf[0], nil)
	return j, err
}
