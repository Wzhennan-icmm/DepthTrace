package main

// scan: many counting rules on the same regions in one pass. For every base
// the lowest and highest depth over the rules, how many rules reach each
// threshold and which do not; per interval and rule the usual sums; and all
// pairwise threshold changes, each with the compare command that lists its
// reasons and reads. One rule is the base the others are compared with; the
// order of the rules changes nothing but the order of the rows.

import (
	"bufio"
	"context"
	"errors"
	"flag"
	"fmt"
	"math/bits"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

const maxRules = 64

type namedRule struct {
	Name string
	P    Policy
	F    Filter
}

type scanJob struct {
	bf        *BamFile
	rules     []namedRule
	base      int
	thr       []int
	regions   []Region
	bedPath   string
	positions string // auto | all | depends | none
	gzip      string
	identity  string
	annot     *Annotation
	annotPath string
	fig       figArgs
	argv      []string
	replayOf  string
	shown     string // path of the BAM as written into the tables
}

// scanIv accumulates one interval.
type scanIv struct {
	iv         *cmpInterval
	sum        []uint64
	cov        []int64
	reach      [][]int64 // per threshold, per rule
	all, none  []int64   // per threshold: bases every rule / no rule reaches
	minD, maxD []int32   // per rule
}

func newScanIv(iv *cmpInterval, nr, nt int) *scanIv {
	x := &scanIv{iv: iv, sum: make([]uint64, nr), cov: make([]int64, nr), reach: make([][]int64, nt), all: make([]int64, nt), none: make([]int64, nt),
		minD: make([]int32, nr), maxD: make([]int32, nr)}
	for k := range x.reach {
		x.reach[k] = make([]int64, nr)
	}
	for i := range x.minD {
		x.minD[i] = 1<<31 - 1
	}
	return x
}

func (x *scanIv) add(o *scanIv) {
	for i := range x.sum {
		x.sum[i] += o.sum[i]
		x.cov[i] += o.cov[i]
		x.minD[i], x.maxD[i] = min(x.minD[i], o.minD[i]), max(x.maxD[i], o.maxD[i])
	}
	for k := range x.reach {
		for i := range x.reach[k] {
			x.reach[k][i] += o.reach[k][i]
		}
		x.all[k] += o.all[k]
		x.none[k] += o.none[k]
	}
}

// scanRun is a run of bases with the same lowest and highest depth and the
// same rules reaching every threshold (bit i: rule i).
type scanRun struct {
	tid    int
	s, e   int64
	mn, mx int32
	mask   []uint64
}

// scanLines are the lines of a file for consecutive runs. The first and the
// last run stay apart, because they may go on in the piece before or after.
type scanLines struct {
	n           int
	first, last scanRun
	text        []byte // the lines of the others
}

var scanTexts = sync.Pool{New: func() any { return new([]byte) }}

func (l *scanLines) add(r scanRun, line func(b []byte, r *scanRun) []byte) {
	switch l.n {
	case 0:
		l.first = r
	case 1:
		l.last = r
		l.text = (*scanTexts.Get().(*[]byte))[:0]
	default:
		l.text = line(l.text, &l.last)
		l.last = r
	}
	l.n++
}

// end returns the run added last.
func (l *scanLines) end() *scanRun {
	if l.n > 1 {
		return &l.last
	}
	return &l.first
}

// scanWriter puts the lines of the pieces together.
type scanWriter struct {
	w    *bufio.Writer
	line func(b []byte, r *scanRun) []byte
	same func(a, b *scanRun) bool // b, which follows a at once, goes on with it
	open scanRun
	b    []byte
}

func (x *scanWriter) flush() error {
	if x.open.e <= x.open.s {
		return nil
	}
	x.b = x.line(x.b[:0], &x.open)
	x.open = scanRun{}
	_, err := x.w.Write(x.b)
	return err
}

func (x *scanWriter) add(l *scanLines) error {
	if l.n == 0 {
		return nil
	}
	if o := &x.open; o.s < o.e && o.tid == l.first.tid && o.e == l.first.s && x.same(o, &l.first) {
		o.e = l.first.e
	} else {
		if err := x.flush(); err != nil {
			return err
		}
		x.open = l.first
	}
	if l.n == 1 {
		return nil
	}
	if err := x.flush(); err != nil {
		return err
	}
	x.open = l.last
	_, err := x.w.Write(l.text)
	scanTexts.Put(&l.text)
	return err
}

type scanPart struct {
	pos  scanLines   // of positions.tsv
	deps []scanLines // of depends_T.bed
	ivs  []*scanIv
	hist []map[uint64]int64 // per threshold: bases by set of rules reaching it
}

type scanResult struct {
	ivs     []*scanIv
	union   int64
	hist    []map[uint64]int64
	counts  []ruleCounts
	outputs []string
}

// scanBuf is the memory of a piece: sets of positions (posbits.go), and the
// lowest and highest depth over the rules.
type scanBuf struct {
	sets   []uint64
	mn, mx []int32
}

var scanBufs = sync.Pool{New: func() any { return new(scanBuf) }}

// posLine appends the line of a run to positions.tsv.
func (j *scanJob) posLine(b []byte, r *scanRun) []byte {
	b = append(b, j.bf.Refs[r.tid].Name...)
	b = appendInts(b, r.s, r.e, int64(r.mn), int64(r.mx))
	for _, m := range r.mask {
		b = append(appendInts(b, int64(bits.OnesCount64(m))), '\t')
		b = j.ruleNames(b, j.full()&^m)
		b = append(b, '\t')
		b = j.ruleNames(b, j.changed(m))
	}
	return append(b, '\n')
}

// depLine appends the line of a run to depends_T.bed; its mask is that of T.
func (j *scanJob) depLine(b []byte, r *scanRun) []byte {
	m, chrom := r.mask[0], j.bf.Refs[r.tid].Name
	b = appendInts(append(b, chrom...), r.s, r.e, int64(bits.OnesCount64(m)))
	b = append(b, '/')
	b = strconv.AppendInt(b, int64(len(j.rules)), 10)
	b = append(b, '\t')
	b = j.ruleNames(b, j.full()&^m)
	b = append(b, '\t')
	b = j.ruleNames(b, j.changed(m))
	b = append(append(b, '\t'), chrom...)
	b = strconv.AppendInt(append(b, ':'), r.s+1, 10)
	b = strconv.AppendInt(append(b, '-'), r.e, 10)
	if j.annot != nil {
		b = append(b, '\t')
		b = append(b, geneNames(j.annot, chrom, r.s, r.e)...)
	}
	return append(b, '\n')
}

// sameDeps tells whether two runs have the same rules.
func sameDeps(a, b *scanRun) bool { return a.mask[0] == b.mask[0] }

// sameRun tells whether two runs have the same values.
func sameRun(a, b *scanRun) bool {
	return a.mn == b.mn && a.mx == b.mx && slices.Equal(a.mask, b.mask)
}

func (j *scanJob) work(ivx *intervalIndex, wantRuns bool) func(p *depthPiece) any {
	nr, nt := len(j.rules), len(j.thr)
	full := j.full()
	return func(p *depthPiece) any {
		out := &scanPart{hist: make([]map[uint64]int64, nt), deps: make([]scanLines, nt)}
		n, nw := p.N, (p.N+63)>>6
		buf := scanBufs.Get().(*scanBuf)
		defer scanBufs.Put(buf)
		// Per threshold the positions that each rule reaches, that all of them
		// and that any of them reach, and those where the rules that do are not
		// the same as at the position before. At the end the latter for any
		// threshold.
		buf.sets = wordsFor(buf.sets, (nt*(nr+3)+1)*nw<<6)
		set := func(k, i int) []uint64 { return buf.sets[(k*(nr+3)+i)*nw:][:nw] }
		moved := set(nt, 0)
		clear(moved)
		// rules returns the set of rules that reach threshold k at position i
		rules := func(k, i int) (m uint64) {
			w := buf.sets[k*(nr+3)*nw+i>>6:]
			for r := 0; r < nr; r++ {
				m |= w[r*nw] >> (i & 63) & 1 << r
			}
			return
		}
		for k, T := range j.thr {
			all, some, turn := set(k, nr), set(k, nr+1), set(k, nr+2)
			clear(some)
			clear(turn)
			for i := range all {
				all[i] = ^uint64(0)
			}
			for r, d := range p.D {
				w := set(k, r)
				reachBits(w, d[:n], int32(min(int64(T), 1<<31-1)))
				last := w[0] & 1
				for i, x := range w {
					all[i] &= x
					some[i] |= x
					turn[i] |= x ^ (x<<1 | last)
					last = x >> 63
				}
			}
			if n&63 != 0 { // nothing after the end
				turn[nw-1] &= 1<<(n&63) - 1
			}
			h := map[uint64]int64{}
			from := 0
			for i, x := range turn {
				moved[i] |= x
				for ; x != 0; x &= x - 1 {
					at := i<<6 + bits.TrailingZeros64(x)
					h[rules(k, from)] += int64(at - from)
					from = at
				}
			}
			h[rules(k, from)] += int64(n - from)
			out.hist[k] = h
		}
		// runs cuts the positions [s, e) into runs of equal values
		var masks []uint64
		runs := func(s, e int) {
			buf.mn, buf.mx = grow(buf.mn, e-s), grow(buf.mx, e-s)
			mn, mx := buf.mn[:e-s], buf.mx[:e-s]
			copy(mn, p.D[0][s:e])
			copy(mx, p.D[0][s:e])
			for _, d := range p.D[1:] {
				d := d[s:e]
				for i := range mn {
					mn[i], mx[i] = min(mn[i], d[i]), max(mx[i], d[i])
				}
			}
			for i := 0; i < len(mn); {
				q := i + 1
				for q < len(mn) && mn[q] == mn[i] && mx[q] == mx[i] && moved[(s+q)>>6]>>((s+q)&63)&1 == 0 {
					q++
				}
				if cap(masks)-len(masks) < nt {
					masks = make([]uint64, 0, 256*nt)
				}
				at := len(masks)
				r := scanRun{tid: p.Tid, s: p.Start + int64(s+i), e: p.Start + int64(s+q), mn: mn[i], mx: mx[i]}
				for k := 0; k < nt; k++ {
					m := rules(k, s+i)
					masks = append(masks, m)
					if m == 0 || m == full {
						continue
					}
					d := &out.deps[k]
					if o := d.end(); d.n > 0 && o.e == r.s && o.mask[0] == m {
						o.e = r.e
						continue
					}
					r.mask = masks[at+k : at+k+1 : at+k+1]
					d.add(r, j.depLine)
				}
				r.mask = masks[at:len(masks):len(masks)]
				out.pos.add(r, j.posLine)
				i = q
			}
		}
		switch {
		case !wantRuns:
		case j.positions == "depends": // no need to look at the others
			from := -1
			for i := 0; i < nw; i++ {
				var x uint64
				for k := 0; k < nt; k++ {
					x |= set(k, nr+1)[i] &^ set(k, nr)[i]
				}
				if i == nw-1 && n&63 != 0 {
					x &= 1<<(n&63) - 1
				}
				for b := 0; b < 64; {
					if from < 0 {
						if b += bits.TrailingZeros64(x >> b); b < 64 {
							from = i<<6 + b
						}
					} else if b += bits.TrailingZeros64(^x >> b); b < 64 {
						runs(from, i<<6+b)
						from = -1
					}
				}
			}
			if from >= 0 {
				runs(from, n)
			}
		default:
			runs(0, n)
		}
		ivx.each(p.Tid, p.Start, p.Start+int64(n), func(iv *cmpInterval) {
			s, e := int(max(iv.Start, p.Start)-p.Start), int(min(iv.End, p.Start+int64(n))-p.Start)
			x := newScanIv(iv, nr, nt)
			for r, d := range p.D {
				st := depStat(d[s:e])
				x.sum[r], x.cov[r], x.minD[r], x.maxD[r] = st.sum, int64(e-s)-int64(st.zeros), int32(st.mn), int32(st.mx)
			}
			for k := range j.thr {
				for r := range x.reach[k] {
					x.reach[k][r] = int64(countBits(set(k, r), s, e))
				}
				x.all[k], x.none[k] = int64(countBits(set(k, nr), s, e)), int64(e-s-countBits(set(k, nr+1), s, e))
			}
			out.ivs = append(out.ivs, x)
		})
		return out
	}
}

// ruleNames lists the rules of a set by name in the order of the rules.
func (j *scanJob) ruleNames(b []byte, set uint64) []byte {
	if set == 0 {
		return append(b, '-')
	}
	first := true
	for ; set != 0; set &= set - 1 {
		if !first {
			b = append(b, ',')
		}
		first = false
		b = append(b, j.rules[bits.TrailingZeros64(set)].Name...)
	}
	return b
}

func (j *scanJob) full() uint64 {
	if len(j.rules) == 64 {
		return ^uint64(0)
	}
	return uint64(1)<<len(j.rules) - 1
}

// changed is the set of rules on the other side of the threshold than the base.
func (j *scanJob) changed(reach uint64) uint64 {
	if reach>>j.base&1 != 0 {
		return j.full() &^ reach
	}
	return reach
}

func (j *scanJob) run(ctx context.Context, dir string, threads int) (*scanResult, error) {
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return nil, err
	}
	res := &scanResult{hist: make([]map[uint64]int64, len(j.thr))}
	for k := range res.hist {
		res.hist[k] = map[uint64]int64{}
	}
	for _, r := range mergeRegions(j.regions) {
		res.union += r.End - r.Start
	}
	if j.positions == "auto" {
		j.positions = "all"
		if res.union > bigRegions {
			j.positions = "depends"
		}
	}
	gz := j.gzip == "yes" || j.gzip != "no" && res.union > bigRegions
	var ivs []*cmpInterval
	for i, r := range j.regions {
		iv := &cmpInterval{ID: i + 1, Name: r.Name, Region: i + 1, Tid: r.Tid, Start: r.Start, End: r.End}
		ivs = append(ivs, iv)
		res.ivs = append(res.ivs, newScanIv(iv, len(j.rules), len(j.thr)))
	}
	type outFile struct {
		bw    *bufio.Writer
		close func() error
	}
	open := func(name string, big bool) (*outFile, error) {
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
		f := &outFile{bw: bufio.NewWriterSize(hw, 1<<18)}
		f.close = func() error {
			err := f.bw.Flush()
			if e := cl(); err == nil {
				err = e
			}
			return err
		}
		res.outputs = append(res.outputs, p)
		return f, nil
	}
	var files []*outFile
	closeAll := func() (err error) {
		for _, f := range files {
			if e := f.close(); err == nil {
				err = e
			}
		}
		files = nil
		return
	}
	defer closeAll()
	var pos *outFile
	var deps []*outFile
	if j.positions != "none" {
		var err error
		if pos, err = open("positions.tsv", true); err != nil {
			return nil, err
		}
		files = append(files, pos)
		fmt.Fprintf(pos.bw, "# lowest and highest depth over %d rules and the rules on either side of each threshold; runs of equal values, 0-based half-open; base rule: %s\n", len(j.rules), j.rules[j.base].Name)
		fmt.Fprint(pos.bw, "#chrom\tstart\tend\tmin_depth\tmax_depth")
		for _, T := range j.thr {
			fmt.Fprintf(pos.bw, "\treach_%d\tbelow_%d\tchanged_%d", T, T, T)
		}
		fmt.Fprintln(pos.bw)
		for _, T := range j.thr {
			f, err := open(fmt.Sprintf("depends_%d.bed", T), true)
			if err != nil {
				return nil, err
			}
			files, deps = append(files, f), append(deps, f)
			fmt.Fprintf(f.bw, "track name=\"rule-dependent %dx\" description=\"%s: bases that reach %dx under some rules only (0-based, half-open)\"\n", T, toolName, T)
			fmt.Fprint(f.bw, "#chrom\tstart\tend\treach\tbelow_rules\tchanged_rules\tlocus")
			if j.annot != nil {
				fmt.Fprint(f.bw, "\tgenes")
			}
			fmt.Fprintln(f.bw)
		}
	}
	writers := make([]*scanWriter, 0, 1+len(deps)) // of positions.tsv and depends_T.bed
	if pos != nil {
		writers = append(writers, &scanWriter{w: pos.bw, line: j.posLine, same: sameRun})
		for _, f := range deps {
			writers = append(writers, &scanWriter{w: f.bw, line: j.depLine, same: sameDeps})
		}
	}
	fs := make([]Filter, len(j.rules))
	for i, r := range j.rules {
		fs[i] = r.F
	}
	var err error
	res.counts, err = multiDepth(ctx, []depthSource{{bf: j.bf, fs: fs}}, j.regions, threads, nil, j.work(newIntervalIndex(ivs), pos != nil), func(v any) error {
		p := v.(*scanPart)
		for _, x := range p.ivs {
			res.ivs[x.iv.ID-1].add(x)
		}
		for k, h := range p.hist {
			for m, n := range h {
				res.hist[k][m] += n
			}
		}
		for k, x := range writers {
			l := &p.pos
			if k > 0 {
				l = &p.deps[k-1]
			}
			if err := x.add(l); err != nil {
				return err
			}
		}
		return nil
	})
	if err != nil {
		return nil, err
	}
	for _, x := range writers {
		if err := x.flush(); err != nil {
			return nil, err
		}
	}
	late := res.outputs
	res.outputs = nil
	for _, t := range []struct {
		name  string
		write func(w *bufio.Writer)
	}{{"rules.tsv", func(w *bufio.Writer) { j.writeRules(w, res) }}, {"intervals.tsv", func(w *bufio.Writer) { j.writeScanIntervals(w, res) }},
		{"interval_rules.tsv", func(w *bufio.Writer) { j.writeIntervalRules(w, res) }}, {"changes.tsv", func(w *bufio.Writer) { j.writeChanges(w, res) }},
		{"pairs.tsv", func(w *bufio.Writer) { j.writePairs(w, res) }}} {
		f, err := open(t.name, false)
		if err != nil {
			return nil, err
		}
		t.write(f.bw)
		if err := f.close(); err != nil {
			return nil, err
		}
	}
	res.outputs = append(res.outputs, late...)
	return res, closeAll()
}

// ruleDiff lists the fields in which a rule differs from the base.
func ruleDiff(base, p Policy) string {
	var out []string
	add := func(name string, a, b any) {
		if a != b {
			out = append(out, fmt.Sprintf("%s: %v -> %v", name, a, b))
		}
	}
	add("exclude_flags", base.ExcludeFlags, p.ExcludeFlags)
	add("require_flags", base.RequireFlags, p.RequireFlags)
	add("min_mapq", base.MinMapQ, p.MinMapQ)
	add("mapq255", base.MapQ255, p.MapQ255)
	add("unique", base.Unique, p.Unique)
	add("primary", base.Primary, p.Primary)
	add("min_identity", base.MinIdentity, p.MinIdentity)
	add("identity_unknown", base.IdentityUnknown, p.IdentityUnknown)
	add("min_aligned_length", base.MinAlignedLength, p.MinAlignedLength)
	add("count_deletions", base.CountDeletions, p.CountDeletions)
	add("mate_overlap_once", base.overlapRule(), p.overlapRule())
	add("min_base_quality", base.MinBaseQuality, p.MinBaseQuality)
	add("base_quality_unknown", base.BaseQualUnknown, p.BaseQualUnknown)
	if len(out) == 0 {
		return "-"
	}
	return strings.Join(out, "; ")
}

func (j *scanJob) unionSums(res *scanResult) (sum []uint64) {
	sum = make([]uint64, len(j.rules))
	for _, x := range res.ivs {
		for r, s := range x.sum {
			sum[r] += s
		}
	}
	return
}

func (j *scanJob) writeRules(w *bufio.Writer, res *scanResult) {
	fmt.Fprint(w, "#id\tname\tbase\treads\tidentity_unknown\tmapq255\tbase_quality_unknown")
	for _, T := range j.thr {
		fmt.Fprintf(w, "\treach_%d\treach_%d(%%)", T, T)
	}
	fmt.Fprintln(w, "\tdiffers_from_base\trule")
	for i, r := range j.rules {
		c := res.counts[i]
		base := "no"
		if i == j.base {
			base = "yes"
		}
		fmt.Fprintf(w, "%d\t%s\t%s\t%d\t%d\t%d\t%d", i+1, r.Name, base, c.Reads, c.NoIdent, c.MapQ255, c.NoQual)
		for k := range j.thr {
			var n int64
			for m, b := range res.hist[k] {
				if m>>i&1 != 0 {
					n += b
				}
			}
			fmt.Fprintf(w, "\t%d\t%.2f", n, 100*float64(n)/float64(max(res.union, 1)))
		}
		fmt.Fprintf(w, "\t%s\t%s\n", ruleDiff(j.rules[j.base].P, r.P), policySpec(r.P))
	}
}

// writeScanIntervals writes one row per interval: the range of the mean
// depth over the rules, and how many bases reach each threshold under every
// rule, under none, or only under some (the conclusion depends on the rule).
func (j *scanJob) writeScanIntervals(w *bufio.Writer, res *scanResult) {
	fmt.Fprint(w, "#id\tname\tchrom\tstart\tend\tlength\tmean_min\tmean_max\trule_min\trule_max")
	for _, T := range j.thr {
		fmt.Fprintf(w, "\tall_reach_%d\tnone_reach_%d\tdepends_%d", T, T, T)
	}
	fmt.Fprintln(w)
	for _, x := range res.ivs {
		L := x.iv.End - x.iv.Start
		lo, hi := 0, 0
		for r := range x.sum {
			// ties go to the name, not the position, so that the order of the
			// rules does not matter
			if x.sum[r] < x.sum[lo] || x.sum[r] == x.sum[lo] && j.rules[r].Name < j.rules[lo].Name {
				lo = r
			}
			if x.sum[r] > x.sum[hi] || x.sum[r] == x.sum[hi] && j.rules[r].Name < j.rules[hi].Name {
				hi = r
			}
		}
		fmt.Fprintf(w, "%d\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s", x.iv.ID, tsvSafe(x.iv.Name), j.bf.Refs[x.iv.Tid].Name, x.iv.Start, x.iv.End, L,
			f3(float64(x.sum[lo])/float64(L)), f3(float64(x.sum[hi])/float64(L)), j.rules[lo].Name, j.rules[hi].Name)
		for k := range j.thr {
			fmt.Fprintf(w, "\t%d\t%d\t%d", x.all[k], x.none[k], L-x.all[k]-x.none[k])
		}
		fmt.Fprintln(w)
	}
}

func (j *scanJob) writeIntervalRules(w *bufio.Writer, res *scanResult) {
	fmt.Fprint(w, "#id\tname\tchrom\tstart\tend\tlength\trule\tsum\tmean\tcov1(%)\tmin\tmax")
	for _, T := range j.thr {
		fmt.Fprintf(w, "\treach_%d\treach_%d(%%)", T, T)
	}
	fmt.Fprintln(w)
	for _, x := range res.ivs {
		L := float64(x.iv.End - x.iv.Start)
		for r := range j.rules {
			fmt.Fprintf(w, "%d\t%s\t%s\t%d\t%d\t%d\t%s\t%d\t%s\t%.2f\t%d\t%d", x.iv.ID, tsvSafe(x.iv.Name), j.bf.Refs[x.iv.Tid].Name, x.iv.Start, x.iv.End,
				x.iv.End-x.iv.Start, j.rules[r].Name, x.sum[r], f3(float64(x.sum[r])/L), 100*float64(x.cov[r])/L, x.minD[r], x.maxD[r])
			for k := range j.thr {
				fmt.Fprintf(w, "\t%d\t%.2f", x.reach[k][r], 100*float64(x.reach[k][r])/L)
			}
			fmt.Fprintln(w)
		}
	}
}

// writeChanges tells which rule moves how many bases across a threshold
// against the base, and how many of them no other rule moves.
func (j *scanJob) writeChanges(w *bufio.Writer, res *scanResult) {
	fmt.Fprintln(w, "#threshold\trule\tnewly_below\tnewly_above\tonly_this_rule\tdiffers_from_base")
	for k, T := range j.thr {
		for r := range j.rules {
			if r == j.base {
				continue
			}
			var below, above, only int64
			for m, n := range res.hist[k] {
				if j.changed(m)>>r&1 == 0 {
					continue
				}
				if m>>j.base&1 != 0 {
					below += n
				} else {
					above += n
				}
				if j.changed(m) == 1<<r {
					only += n
				}
			}
			fmt.Fprintf(w, "%d\t%s\t%d\t%d\t%d\t%s\n", T, j.rules[r].Name, below, above, only, ruleDiff(j.rules[j.base].P, j.rules[r].P))
		}
	}
}

// writePairs lists every pair of rules with its threshold changes and the
// command that reproduces the comparison with reasons and reads.
func (j *scanJob) writePairs(w *bufio.Writer, res *scanResult) {
	sums := j.unionSums(res)
	fmt.Fprint(w, "#rule_A\trule_B\tdelta_sum_by_row")
	for _, T := range j.thr {
		fmt.Fprintf(w, "\tlost_%d\tgained_%d", T, T)
	}
	fmt.Fprintln(w, "\tcompare_command")
	thr := make([]string, len(j.thr))
	for i, T := range j.thr {
		thr[i] = strconv.Itoa(T)
	}
	where := "-b regions.bed"
	if j.bedPath == "" && len(j.regions) <= 20 {
		var rs []string
		for _, r := range j.regions {
			rs = append(rs, fmt.Sprintf("-R %s:%d-%d", j.bf.Refs[r.Tid].Name, r.Start+1, r.End))
		}
		where = strings.Join(rs, " ")
	} else if j.bedPath != "" {
		where = "-b " + shellQuote(j.bedPath)
	}
	for a := range j.rules {
		for b := a + 1; b < len(j.rules); b++ {
			ra, rb := j.rules[a], j.rules[b]
			fmt.Fprintf(w, "%s\t%s\t%d", ra.Name, rb.Name, int64(sums[a])-int64(sums[b]))
			for k := range j.thr {
				var lost, gained int64
				for m, n := range res.hist[k] {
					switch x, y := m>>a&1, m>>b&1; {
					case x > y:
						lost += n
					case y > x:
						gained += n
					}
				}
				fmt.Fprintf(w, "\t%d\t%d", lost, gained)
			}
			fmt.Fprintf(w, "\t%s compare -i %s%s %s -A \"%s\" -B \"%s\" -T %s -evidence -o %s\n", toolName, shellQuote(j.shown), j.bf.refOption(), where,
				policySpec(ra.P), policySpec(rb.P), strings.Join(thr, ","), shellQuote("compare_"+safeName(ra.Name)+"_vs_"+safeName(rb.Name)))
		}
	}
}

func shellQuote(s string) string {
	if s != "" && strings.IndexFunc(s, func(r rune) bool {
		return !(r >= 'a' && r <= 'z' || r >= 'A' && r <= 'Z' || r >= '0' && r <= '9' || strings.ContainsRune("._-/+:,=@%", r) || r > 127)
	}) < 0 {
		return s
	}
	return "'" + strings.ReplaceAll(s, "'", `'\''`) + "'"
}

func (j *scanJob) manifest(res *scanResult, threads int) *Manifest {
	m := newManifest("scan", j.argv)
	m.addInput(j.bf)
	m.Inputs[0].Path = j.shown // as the tables show it
	m.Inputs[0].Identity = "light"
	if j.identity == "file" {
		m.Inputs[0].Identity = "file"
		if sum, _, err := fileSHA256(j.bf.Path); err == nil {
			m.Inputs[0].FileSHA256 = sum
		}
	}
	m.Policies = map[string]Policy{}
	var order []string
	m.Counts = map[string]uint64{}
	for i, r := range j.rules {
		m.Policies[r.Name] = r.P
		order = append(order, r.Name)
		c := res.counts[i]
		m.Counts[r.Name+"_reads"], m.Counts[r.Name+"_mapq255"] = c.Reads, c.MapQ255
		m.Counts[r.Name+"_identity_unknown"], m.Counts[r.Name+"_base_quality_unknown"] = c.NoIdent, c.NoQual
	}
	var tids []int
	for i, r := range j.regions {
		m.Regions = append(m.Regions, regionInfo(j.bf, r, i+1))
		tids = append(tids, r.Tid)
	}
	m.useSeqs(j.bf, tids)
	m.Params = map[string]any{"mode": "scan", "rules": order, "base": j.rules[j.base].Name, "thresholds": j.thr, "positions": j.positions, "bed": j.bedPath}
	if j.annotPath != "" {
		m.addAnnotation(j.annotPath)
	}
	if j.replayOf != "" {
		m.Params["replay_of"] = j.replayOf
	}
	m.Presentation = map[string]any{"gzip": j.gzip, "zlevel": bgzfLevel, "threads": threads}
	m.Definitions = map[string]string{
		"min_max":   "min_depth / max_depth = 同一位点在各规则下深度的最小值和最大值，与规则顺序无关",
		"reach":     "reach_T = 深度 ≥ T 的规则数；below_T = 深度 < T 的规则；changed_T = 与基准规则分处阈值两侧的规则",
		"depends":   "depends_T.bed = 只有部分规则达到 T 的位点：该处“是否低覆盖”的结论取决于规则",
		"changes":   "changes.tsv：相对基准规则新下穿 / 新上穿的碱基数（并集去重）；only_this_rule = 只有这一条规则改变结论的碱基数",
		"pairs":     "pairs.tsv：两两比较的下穿 / 上穿（并集去重）与总差（按输入行累计），compare_command 可直接复现并给出原因和 reads",
		"rule_same": "每条规则的计数与单独运行 depth / compare 相同（同一计数规则版本）",
	}
	sm := map[string]any{"rules": len(j.rules), "intervals": len(j.regions), "union_length": res.union}
	for k, T := range j.thr {
		all, none := res.hist[k][j.full()], res.hist[k][0]
		sm[fmt.Sprintf("all_reach_%d", T)], sm[fmt.Sprintf("none_reach_%d", T)] = all, none
		sm[fmt.Sprintf("depends_%d", T)] = res.union - all - none
	}
	m.Summary = sm
	return m
}

func (j *scanJob) main(ctx context.Context, dir string, threads int) int {
	t0 := time.Now()
	fail := func(err error) int {
		printError(err)
		return 1
	}
	res, err := j.run(ctx, dir, threads)
	if err != nil {
		return fail(err)
	}
	m := j.manifest(res, threads)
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
	if err := add(res.outputs, "numeric"); err != nil {
		return fail(err)
	}
	if j.fig.on() {
		files, err := j.figures(ctx, res, dir, threads)
		if err == nil {
			err = add(files, "figure")
		}
		if err != nil {
			return fail(err)
		}
		for _, p := range files {
			fmt.Fprintln(os.Stderr, "图:", p)
		}
		m.Presentation["figure"] = j.fig.params()
	}
	if err := m.write(filepath.Join(dir, "manifest.json")); err != nil {
		return fail(err)
	}
	fmt.Fprintf(os.Stderr, "%d 条规则，%d 个区间，并集 %d bp；基准规则 %s（%s）\n", len(j.rules), len(j.regions), res.union, j.rules[j.base].Name, j.rules[j.base].P.String())
	for k, T := range j.thr {
		all, none := res.hist[k][j.full()], res.hist[k][0]
		fmt.Fprintf(os.Stderr, "%d×: %d bp 在所有规则下达标，%d bp 在所有规则下都不达标，%d bp 的结论取决于规则\n", T, all, none, res.union-all-none)
		type row struct {
			name         string
			below, above int64
		}
		var rows []row
		for r := range j.rules {
			if r == j.base {
				continue
			}
			x := row{name: j.rules[r].Name}
			for m, n := range res.hist[k] {
				if j.changed(m)>>r&1 != 0 {
					if m>>j.base&1 != 0 {
						x.below += n
					} else {
						x.above += n
					}
				}
			}
			rows = append(rows, x)
		}
		sort.SliceStable(rows, func(a, b int) bool { return rows[a].below+rows[a].above > rows[b].below+rows[b].above })
		for i, x := range rows {
			if i == 8 {
				fmt.Fprintf(os.Stderr, "    … 其余 %d 条见 changes.tsv\n", len(rows)-i)
				break
			}
			fmt.Fprintf(os.Stderr, "    %-18s 新下穿 %d bp，新上穿 %d bp\n", x.name, x.below, x.above)
		}
	}
	fmt.Fprintf(os.Stderr, "输出目录: %s（清单 manifest.json）\n完成，用时 %.2fs（%d 线程）\n", dir, time.Since(t0).Seconds(), threads)
	return 0
}

// ---------------------------------------------------------------- command line

// parseRule reads "name:rule", a rule, or a JSON file; the default name is
// the text of the rule.
func parseRule(arg string) (namedRule, error) {
	arg = strings.TrimSpace(arg)
	name, spec := "", arg
	if _, err := os.Stat(arg); err != nil {
		if a, b, ok := strings.Cut(arg, ":"); ok && !strings.Contains(a, "=") && !strings.Contains(a, ",") {
			name, spec = strings.TrimSpace(a), b
		}
	}
	p, err := ParsePolicy(spec, "")
	if err != nil {
		return namedRule{}, err
	}
	if name == "" {
		name = p.Name
	}
	if name == "" {
		if name = spec; name == "" {
			name = "default"
		}
		if strings.HasSuffix(strings.ToLower(name), ".json") {
			name = strings.TrimSuffix(filepath.Base(name), filepath.Ext(name))
		}
	}
	return newRule(name, p)
}

func newRule(name string, p Policy) (namedRule, error) {
	f, err := p.Filter()
	if err != nil {
		return namedRule{}, err
	}
	name = strings.NewReplacer(",", "+", "\t", " ", "\n", " ", "\r", " ").Replace(strings.TrimSpace(name))
	return namedRule{Name: name, P: PolicyOf(f, name), F: f}, nil
}

// varyRules changes one item of the base at a time: "q=10,20,30" gives three
// rules, a bare switch such as "s" or "P" one.
func varyRules(base namedRule, spec string) ([]namedRule, error) {
	k, vals, has := strings.Cut(spec, "=")
	k = strings.TrimSpace(k)
	list := []string{""}
	if has {
		list = strings.Split(vals, ",")
	}
	var out []namedRule
	for _, v := range list {
		item := k
		if has {
			if v = strings.TrimSpace(v); v == "" {
				continue
			}
			item += "=" + v
		}
		r, err := parseRule(policySpec(base.P) + "," + item)
		if err != nil {
			return nil, fmt.Errorf("-vary %s: %w", spec, err)
		}
		r.Name = item
		r.P.Name = item
		out = append(out, r)
	}
	return out, nil
}

// addRules appends rules that count differently from those already there.
func addRules(have, more []namedRule) ([]namedRule, error) {
	for _, r := range more {
		dup := false
		for _, h := range have {
			if h.F == r.F {
				fmt.Fprintf(os.Stderr, "提示: 规则 %s 与 %s 完全相同，只保留后者\n", r.Name, h.Name)
				dup = true
				break
			}
			if h.Name == r.Name {
				return nil, fmt.Errorf("两条不同的规则都叫 %q，请用 名称:规则 区分", r.Name)
			}
		}
		if !dup {
			have = append(have, r)
		}
	}
	return have, nil
}

func runScan(args []string) int {
	fs := flag.NewFlagSet("scan", flag.ExitOnError)
	in := fs.String("i", "", "输入 BAM 或 CRAM（坐标排序）")
	out := fs.String("o", "", "输出目录")
	fs.StringVar(out, "out", "", "同 -o")
	var regs, rules, vary multiFlag
	fs.Var(&regs, "R", "扫描的区域，如 chr1:100,001-110,000（可多次或逗号分隔）")
	fs.Var(&regs, "region", "同 -R")
	bed := fs.String("b", "", "扫描的区域 BED 文件（每行一个区间，保留名称和顺序）")
	gff := fs.String("g", "", "基因注释 GFF3/GTF/BED：区间标出所在基因，图中画基因轨道，-G 按它找基因")
	genes := fs.String("G", "", "按基因指定区域：基因名/ID，逗号分隔，或 @文件；需要 -g")
	feature := fs.String("f", "gene", "-G 取基因的哪一部分: gene | exon | CDS")
	fs.Var(&rules, "P", "一条规则（可多次）：\"名称:规则\"、规则简写（如 \"q=30,P\"）或 JSON 文件；第一条为基准，-base 可另选")
	fs.Var(&vary, "vary", "从基准规则出发每次只改一项（可多次），如 -vary q=10,20,30 -vary bq=13,20 -vary s -vary P")
	baseName := fs.String("base", "", "基准规则的名称（默认第一条；没有 -P 时基准为默认规则）")
	thr := fs.String("T", "10", "覆盖阈值（可逗号分隔多个）")
	positions := fs.String("positions", "auto", "逐位点结果 positions.tsv: all 全部位点 | depends 只写结论取决于规则的位点 | none | auto（合计 ≤10 Mb 时 all，否则 depends）")
	gz := fs.String("gz", "auto", "逐位点文件是否 BGZF 压缩: auto（合计 >10 Mb 时）| yes | no")
	identity := fs.String("identity", "light", "清单记录的输入身份: light（大小、修改时间、头部、索引）| file（再加整个输入文件的 SHA-256）")
	var fig figArgs
	fig.addFlags(fs)
	addRefFlag(fs)
	threads := addThreadsFlag(fs)
	addIndexFlag(fs)
	zlevel := addZLevelFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, `用法: depthtrace scan -i in.bam (-R 区域 | -b 区域.bed | -G 基因 -g 注释) -T 20 -P 规则 [-P 规则 ...] [-vary q=10,20,30] -o 目录

一次解压同时按多套规则计数，回答“低覆盖的结论是否依赖某个参数”。
输出: positions.tsv（每个位点的最小、最大深度、达标规则数、触发变化的规则）、depends_T.bed（结论取决于规则的区间）、
     intervals.tsv（每个区间一行）、interval_rules.tsv（区间 × 规则）、changes.tsv（每条规则相对基准的下穿/上穿）、
     pairs.tsv（两两比较及对应的 compare 命令）、rules.tsv、manifest.json（可用 replay 复算）`)
		fs.PrintDefaults()
	}
	localize(fs, "scan")
	if files := parseArgs(fs, args); *in == "" && len(files) > 0 {
		*in = files[0]
	}
	fail := func(code int, err error) int {
		printError(err)
		return code
	}
	if *in == "" || *out == "" {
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
	if !contains([]string{"auto", "all", "depends", "none"}, *positions) || !contains([]string{"auto", "yes", "no"}, *gz) || !contains([]string{"light", "file"}, *identity) {
		return fail(2, errors.New("-positions 只能是 auto、all、depends 或 none；-gz 只能是 auto、yes 或 no；-identity 只能是 light 或 file"))
	}
	j := &scanJob{shown: *in, bedPath: *bed, positions: *positions, gzip: *gz, identity: *identity, annotPath: *gff, fig: fig, argv: os.Args}
	var err error
	if j.thr, err = parseThresholds(*thr); err != nil {
		return fail(2, err)
	}
	if len(rules) == 0 {
		rules = multiFlag{"default"}
	}
	for _, a := range rules {
		r, err := parseRule(a)
		if err != nil {
			return fail(2, fmt.Errorf("规则 %q: %w", a, err))
		}
		if j.rules, err = addRules(j.rules, []namedRule{r}); err != nil {
			return fail(2, err)
		}
	}
	if err := j.setBase(*baseName); err != nil {
		return fail(2, err)
	}
	for _, v := range vary {
		more, err := varyRules(j.rules[j.base], v)
		if err != nil {
			return fail(2, err)
		}
		if j.rules, err = addRules(j.rules, more); err != nil {
			return fail(2, err)
		}
	}
	if len(j.rules) < 2 || len(j.rules) > maxRules {
		return fail(2, fmt.Errorf("需要 2–%d 条不同的规则（现在有 %d 条），用 -P 或 -vary 给出", maxRules, len(j.rules)))
	}
	if *gff != "" {
		if j.annot, err = LoadAnnotation(*gff, nil); err != nil {
			return fail(1, fmt.Errorf("读取注释失败: %w", err))
		}
	}
	ctx, cancel := signalContext()
	defer cancel()
	if j.bf, err = OpenBam(*in); err != nil {
		return fail(1, err)
	}
	defer j.bf.Close()
	if err := ensureIndex(ctx, j.bf, *threads, true); err != nil {
		return fail(1, err)
	}
	a := &compareArgs{regions: regs, bed: *bed, genes: *genes, feature: *feature}
	if j.regions, err = a.regionList(j.bf, j.annot); err != nil {
		return fail(2, err)
	}
	if len(j.regions) == 0 {
		return fail(2, errors.New("需要用 -R、-b 或 -G 指定区域"))
	}
	return j.main(ctx, *out, *threads)
}

func (j *scanJob) setBase(name string) error {
	j.base = 0
	if name == "" {
		return nil
	}
	for i, r := range j.rules {
		if r.Name == name {
			j.base = i
			return nil
		}
	}
	return fmt.Errorf("没有名为 %q 的规则", name)
}

// scanFromManifest rebuilds a scan for replay.
func scanFromManifest(m *Manifest, bf *BamFile, an *Annotation) (*scanJob, error) {
	j := &scanJob{bf: bf, annot: an, gzip: "auto", positions: "all", identity: "light", shown: m.Inputs[0].Path}
	order, _ := m.Params["rules"].([]any)
	for _, x := range order {
		name, _ := x.(string)
		p, ok := m.Policies[name]
		if !ok {
			return nil, fmt.Errorf("清单中没有规则 %q", name)
		}
		r, err := newRule(name, p)
		if err != nil {
			return nil, err
		}
		j.rules = append(j.rules, r)
	}
	if len(j.rules) < 2 || len(j.rules) > maxRules {
		return nil, errors.New("清单中的规则不完整")
	}
	base, _ := m.Params["base"].(string)
	if err := j.setBase(base); err != nil {
		return nil, err
	}
	a, err := argsFromManifest(m)
	if err != nil {
		return nil, err
	}
	if j.thr, err = parseThresholds(a.thr); err != nil {
		return nil, err
	}
	if v, ok := m.Params["positions"].(string); ok {
		j.positions = v
	}
	j.bedPath, j.gzip = a.bed, a.gzip
	if a.identity == "file" {
		j.identity = "file"
	}
	bgzfLevel = *a.zlevel
	if m.Annotation != nil {
		j.annotPath = a.gff
	}
	j.regions, err = a.regionList(bf, nil)
	return j, err
}
