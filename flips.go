package main

// Threshold intervals: the compared bases cut into runs of constant state
// at a threshold T. A base is below or at/above T under each policy, which
// gives four states; "newly below" is where A reaches T and B does not. A
// base that is low under both policies (a deletion, say) is "always low",
// never "newly below".

import (
	"bufio"
	"context"
	"errors"
	"flag"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strings"
)

const (
	stLow   = 0 // below T under both policies
	stBelow = 1 // A >= T, B < T
	stAbove = 2 // B >= T, A < T
	stOK    = 3 // at least T under both
)

var flipNames = [4]string{"always_low", "newly_below", "newly_above", "always_sufficient"}

// flipRun is a run of bases in one state, with the depths under A and B.
type flipRun struct {
	Tid        int
	Start, End int64
	State      int
	SumA, SumB uint64
	MinA, MinB uint32
	MaxA, MaxB uint32
	ok         bool
}

// appendFlips cuts the depths of consecutive bases (the first at pos) into
// runs of constant state. Runs that change nothing are kept only with all.
func appendFlips(dst []flipRun, dA, dB []int32, T uint32, tid int, pos int64, all bool) []flipRun {
	const step = 256
	for i := 0; i < len(dA); {
		// long stretches do not change; what is not kept can be cut anywhere
		for !all && i+step <= len(dA) {
			if lost, gained := crossings(dA[i:i+step], dB[i:i+step], int32(min(T, math.MaxInt32))); lost+gained != 0 {
				break
			}
			i += step
		}
		if i == len(dA) {
			break
		}
		a, b := uint32(dA[i]), uint32(dB[i])
		st := stateOf(a, b, T)
		if !all && (st == stOK || st == stLow) {
			for end := min(i+step, len(dA)); i < end && stateOf(uint32(dA[i]), uint32(dB[i]), T) == st; i++ {
			}
			continue
		}
		r := flipRun{Tid: tid, Start: pos + int64(i), State: st, MinA: a, MaxA: a, MinB: b, MaxB: b, ok: true}
		for ; i < len(dA); i++ {
			a, b = uint32(dA[i]), uint32(dB[i])
			if stateOf(a, b, T) != st {
				break
			}
			r.SumA += uint64(a)
			r.SumB += uint64(b)
			r.MinA, r.MaxA = min(r.MinA, a), max(r.MaxA, a)
			r.MinB, r.MaxB = min(r.MinB, b), max(r.MaxB, b)
		}
		r.End = pos + int64(i)
		dst = append(dst, r)
	}
	return dst
}

func stateOf(a, b, T uint32) int {
	switch {
	case a >= T && b >= T:
		return stOK
	case a >= T:
		return stBelow
	case b >= T:
		return stAbove
	}
	return stLow
}

// flipMerger joins the runs of consecutive tasks, per threshold.
type flipMerger struct {
	out  func(k int, r *flipRun) error
	open []flipRun
}

func (m *flipMerger) add(k int, r *flipRun) error {
	o := &m.open[k]
	if o.ok && o.Tid == r.Tid && o.End == r.Start && o.State == r.State {
		o.End = r.End
		o.SumA += r.SumA
		o.SumB += r.SumB
		o.MinA, o.MaxA = min(o.MinA, r.MinA), max(o.MaxA, r.MaxA)
		o.MinB, o.MaxB = min(o.MinB, r.MinB), max(o.MaxB, r.MaxB)
		return nil
	}
	if err := m.emit(k); err != nil {
		return err
	}
	*o = *r
	return nil
}

func (m *flipMerger) emit(k int) error {
	if !m.open[k].ok {
		return nil
	}
	m.open[k].ok = false
	return m.out(k, &m.open[k])
}

func (m *flipMerger) flush() error {
	for k := range m.open {
		if err := m.emit(k); err != nil {
			return err
		}
	}
	return nil
}

// ---------------------------------------------------------------- files

// flipColors are the itemRgb colours of the states (genome browsers).
var flipColors = [4]string{"138,138,138", "214,40,57", "122,74,158", "214,226,214"}

// flipCols are the columns of a threshold file: BED9 for genome browsers,
// then the depths of the run. locus is 1-based, ready for IGV and for
// `depthtrace evidence -R`.
const flipCols = "#chrom\tstart\tend\tstate\tscore\tstrand\tthickStart\tthickEnd\titemRgb" +
	"\tlength\tA_mean\tB_mean\tA_min\tB_min\tA_max\tB_max\tlocus"

func appendFlipRow(b []byte, chrom string, r *flipRun) []byte {
	L := float64(r.End - r.Start)
	tab := func(v int64) { b = appendInt(append(b, '\t'), v) }
	b = append(b, chrom...)
	tab(r.Start)
	tab(r.End)
	b = append(append(b, '\t'), flipNames[r.State]...)
	b = append(b, "\t0\t."...)
	tab(r.Start)
	tab(r.End)
	b = append(append(b, '\t'), flipColors[r.State]...)
	tab(r.End - r.Start)
	b = appendFix(append(b, '\t'), float64(r.SumA)/L, 3)
	b = appendFix(append(b, '\t'), float64(r.SumB)/L, 3)
	tab(int64(r.MinA))
	tab(int64(r.MinB))
	tab(int64(r.MaxA))
	tab(int64(r.MaxB))
	b = append(append(append(b, '\t'), chrom...), ':')
	b = appendInt(b, r.Start+1)
	return appendInt(append(b, '-'), r.End)
}

// flipFile writes the runs of one threshold.
type flipFile struct {
	path  string
	bw    *bufio.Writer
	close func() error
	bases [4]int64
	n     [4]int64
}

func flipHeader(w io.Writer, T int, genes bool) {
	fmt.Fprintf(w, "track name=\"threshold %dx\" description=\"%s: bases by state at %dx under policies A and B (0-based, half-open)\" itemRgb=\"On\"\n", T, headerTool, T)
	cols := flipCols
	if genes {
		cols += "\tgenes"
	}
	fmt.Fprintln(w, cols)
}

// openFlips creates threshold_T.bed for every threshold of a comparison and
// returns the sink for the engine.
func openFlips(o *CompareOpts, dir string, gz bool, an *Annotation) ([]*flipFile, error) {
	var files []*flipFile
	for _, T := range o.Thresholds {
		p := filepath.Join(dir, fmt.Sprintf("threshold_%d.bed", T))
		if gz {
			p += ".gz"
		}
		w, cl, err := createOut(p, !gz, o.Threads)
		if err != nil {
			return nil, err
		}
		hw := newHashWriter(w)
		setDigest(p, hw)
		f := &flipFile{path: p, bw: bufio.NewWriterSize(hw, 1<<18)}
		f.close = func() error {
			err := f.bw.Flush()
			if e := cl(); err == nil {
				err = e
			}
			return err
		}
		flipHeader(f.bw, T, an != nil)
		files = append(files, f)
	}
	var b []byte
	o.FlipOut = func(k int, r *flipRun) error {
		f := files[k]
		f.n[r.State]++
		f.bases[r.State] += r.End - r.Start
		chrom := o.File.Refs[r.Tid].Name
		b = appendFlipRow(b[:0], chrom, r)
		if an != nil {
			b = append(b, '\t')
			b = append(b, geneNames(an, chrom, r.Start, r.End)...)
		}
		b = append(b, '\n')
		_, err := f.bw.Write(b)
		return err
	}
	return files, nil
}

// ---------------------------------------------------------------- intervals

// flipRow is one listed threshold interval with the bases in its state, its
// genes and the main reasons of the difference.
type flipRow struct {
	flipRun
	Bases int64 // bases in the state (fewer than the length after merging)
	Genes string
	Why   string
}

// parseStates reads a comma-separated list of states; short forms: below,
// above, low, ok; changes = below + above; all.
func parseStates(s string) ([4]bool, error) {
	var out [4]bool
	for _, x := range strings.Split(strings.ToLower(s), ",") {
		switch strings.TrimSpace(x) {
		case "":
		case "all":
			out = [4]bool{true, true, true, true}
		case "changes":
			out[stBelow], out[stAbove] = true, true
		case "below", "newly_below":
			out[stBelow] = true
		case "above", "newly_above":
			out[stAbove] = true
		case "low", "always_low":
			out[stLow] = true
		case "ok", "sufficient", "always_sufficient":
			out[stOK] = true
		default:
			return out, fmt.Errorf("未知的状态 %q（可用 below、above、low、ok、changes、all）", x)
		}
	}
	if out == [4]bool{} {
		return out, errors.New("没有选择任何状态")
	}
	return out, nil
}

type flipQuery struct {
	T      int
	States [4]bool
	MinLen int64
	Merge  int64 // join runs of one state at most this far apart, inside one region
	Why    bool  // second pass: reasons of the listed intervals
}

// listFlips computes the threshold intervals of the regions that pass the
// query, in genome order.
func listFlips(ctx context.Context, bf *BamFile, regions []Region, fa, fb Filter, q flipQuery, an *Annotation, threads int, prog *Progress) ([]flipRow, *CompareOpts, error) {
	var rows []flipRow
	var last [4]int // index+1 of the last run of each state
	o := &CompareOpts{File: bf, Regions: regions, A: fa, B: fb, Thresholds: []int{q.T}, Threads: threads, Tracks: "none", Prog: prog,
		FlipAll: q.States[stLow] || q.States[stOK]}
	exact := map[int][]Region{}
	for _, r := range mergeRegions(regions) {
		exact[r.Tid] = append(exact[r.Tid], r)
	}
	o.FlipOut = func(_ int, r *flipRun) error {
		if !q.States[r.State] {
			return nil
		}
		if k := last[r.State] - 1; k >= 0 && q.Merge > 0 {
			p := &rows[k]
			if p.Tid == r.Tid && r.Start-p.End <= q.Merge && firstRegion(exact[r.Tid], p.Start) == firstRegion(exact[r.Tid], r.Start) {
				p.End = r.End
				p.Bases += r.End - r.Start
				p.SumA, p.SumB = 0, 0 // recomputed below: the gap belongs to the interval now
				p.MinA, p.MaxA = min(p.MinA, r.MinA), max(p.MaxA, r.MaxA)
				p.MinB, p.MaxB = min(p.MinB, r.MinB), max(p.MaxB, r.MaxB)
				return nil
			}
		}
		rows = append(rows, flipRow{flipRun: *r, Bases: r.End - r.Start})
		last[r.State] = len(rows)
		return nil
	}
	if err := Compare(ctx, o); err != nil {
		return nil, nil, err
	}
	if q.MinLen > 1 {
		rows = slices.DeleteFunc(rows, func(r flipRow) bool { return r.Bases < q.MinLen })
	}
	for i := range rows {
		rows[i].Genes = geneNames(an, bf.Refs[rows[i].Tid].Name, rows[i].Start, rows[i].End)
	}
	if len(rows) == 0 || !q.Why && q.Merge == 0 {
		return rows, o, nil
	}
	ivs := make([]Region, len(rows))
	for i, r := range rows {
		ivs[i] = Region{Tid: r.Tid, Start: r.Start, End: r.End}
	}
	w := &CompareOpts{File: bf, Regions: ivs, A: fa, B: fb, Thresholds: []int{q.T}, Threads: threads, Tracks: "none", Prog: prog}
	if err := Compare(ctx, w); err != nil {
		return nil, nil, err
	}
	for i, iv := range w.Intervals {
		rows[i].SumA, rows[i].SumB = iv.sumA, iv.sumB
		rows[i].Why = whyText(iv.reasons)
	}
	return rows, o, nil
}

// whyText lists the exclusive reasons of an interval by the read-bases they
// move, largest first: "A_only:mapq=1200;counting:mate_overlap=80".
func whyText(m map[uint64]*reasonAcc) string {
	var out []string
	rows := reasonTable(m)
	sort.SliceStable(rows, func(i, j int) bool { return rows[i].Plus+rows[i].Minus > rows[j].Plus+rows[j].Minus })
	for _, r := range rows {
		if strings.HasSuffix(r.Kind, "_any") {
			continue
		}
		if len(out) == 4 {
			out = append(out, "...")
			break
		}
		out = append(out, fmt.Sprintf("%s:%s=%d", r.Kind, r.Reasons, r.Plus+r.Minus))
	}
	if len(out) == 0 {
		return "-"
	}
	return strings.Join(out, ";")
}

func runIntervals(args []string) int {
	fs := flag.NewFlagSet("intervals", flag.ExitOnError)
	man := fs.String("manifest", "", "compare 或查看器导出的 manifest.json：从中取输入、两套规则、区域和阈值")
	T := fs.Int("T", 0, "覆盖阈值（默认用清单中的第一个）")
	state := fs.String("state", "changes", "列出哪些状态（逗号分隔）: below 新下穿（A≥T 而 B<T）| above 新上穿 | low 持续低覆盖 | ok 持续达标 | changes 前两种 | all")
	var regs multiFlag
	fs.Var(&regs, "R", "只列此区域内的区间（可多次；默认为清单中的全部区域）")
	fs.Var(&regs, "region", "同 -R")
	gff := fs.String("g", "", "基因注释 GFF3/GTF/BED：增加 genes 列，-G 按它找基因")
	genes := fs.String("G", "", "只列这些基因内的区间：基因名/ID，逗号分隔，或 @文件；需要 -g")
	feature := fs.String("f", "gene", "-G 取基因的哪一部分: gene | exon | CDS")
	minLen := fs.Int64("minlen", 1, "只列状态碱基数不少于此值的区间 (bp)")
	merge := fs.Int64("merge", 0, "把相距不超过此值 (bp) 的同状态区间合并成一个（state_bases 仍为该状态的碱基数）")
	out := fs.String("o", "", "输出 BED 文件（.gz 结尾则 BGZF 压缩）；默认标准输出")
	fs.StringVar(out, "out", "", "同 -o")
	evid := fs.String("evidence", "", "同时写出这些区间内计数不同的全部记录（列同 evidence.tsv，interval_ids 为本列表的 id）")
	addRefFlag(fs)
	threads := addThreadsFlag(fs)
	addIndexFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace intervals -manifest review/manifest.json [-T 20] [-state below] [-g 注释.gff -G 基因 -f CDS] [-o low.bed] [-evidence low.tsv]")
		fmt.Fprintln(os.Stderr, "从“有多少碱基跌破阈值”跳到“在哪里”：列出阈值状态改变的连续区间、所在基因和主要原因，并可直接回读这些区间的 reads。")
		fs.PrintDefaults()
	}
	localize(fs, "intervals")
	fs.Parse(args)
	fail := func(code int, err error) int {
		printError(err)
		return code
	}
	if *man == "" {
		fs.Usage()
		return 2
	}
	if err := useThreads(threads); err != nil {
		return fail(2, err)
	}
	q := flipQuery{T: *T, MinLen: *minLen, Merge: *merge, Why: true}
	var err error
	if q.States, err = parseStates(*state); err != nil {
		return fail(2, err)
	}
	if *T < 0 || *minLen < 0 || *merge < 0 {
		return fail(2, errors.New("-T、-minlen 和 -merge 不能为负数"))
	}
	if *genes != "" && *gff == "" {
		return fail(2, errors.New("-G 需要用 -g 指定注释文件"))
	}
	m, err := readManifest(*man)
	if err != nil {
		return fail(2, err)
	}
	a, err := argsFromManifest(m)
	if err != nil {
		return fail(2, err)
	}
	if q.T == 0 {
		thr, err := parseThresholds(a.thr)
		if err != nil {
			return fail(2, err)
		}
		q.T = thr[0]
	}
	var an *Annotation
	if *gff == "" {
		*gff = a.gff
	}
	if *gff != "" {
		if an, err = LoadAnnotation(*gff, nil); err != nil {
			return fail(1, fmt.Errorf("读取注释失败: %w", err))
		}
	}
	bf, fa, fb, err := openFromManifest(m, *threads)
	if err != nil {
		return fail(1, err)
	}
	defer bf.Close()
	regions, err := a.regionList(bf, nil)
	if err != nil {
		return fail(1, err)
	}
	if len(regs) > 0 || *genes != "" { // only inside these, and only what was compared
		b := &compareArgs{regions: regs, genes: *genes, feature: *feature}
		sel, err := b.regionList(bf, an)
		if err != nil {
			return fail(2, err)
		}
		if regions = intersectRegions(sel, mergeRegions(regions)); len(regions) == 0 {
			return fail(1, errors.New("所选区域或基因不在清单比较的区域内"))
		}
	}
	ctx, cancel := signalContext()
	defer cancel()
	rows, o, err := listFlips(ctx, bf, regions, fa, fb, q, an, *threads, nil)
	if err != nil {
		return fail(1, err)
	}
	var w io.Writer = textOut
	closeFn := func() error { return nil }
	if *out != "" {
		ww, cl, err := createOut(*out, !strings.HasSuffix(*out, ".gz"), *threads)
		if err != nil {
			return fail(1, err)
		}
		w, closeFn = ww, cl
	}
	bw := bufio.NewWriterSize(w, 1<<18)
	pa, pb := m.Policies["A"], m.Policies["B"]
	fmt.Fprintf(bw, "track name=\"threshold %dx\" description=\"%s intervals from %s (0-based, half-open)\" itemRgb=\"On\"\n", q.T, toolName, strings.ReplaceAll(*man, "\"", "'"))
	fmt.Fprintf(bw, "# A: %s\n# B: %s\n", pa.String(), pb.String())
	fmt.Fprintln(bw, flipCols+"\tstate_bases\tid\tgenes\treasons")
	var n [4]int
	var bases [4]int64
	for i := range rows {
		r := &rows[i]
		n[r.State]++
		bases[r.State] += r.Bases
		g := r.Genes
		if g == "" {
			g = "-"
		}
		b := appendFlipRow(nil, bf.Refs[r.Tid].Name, &r.flipRun)
		b = fmt.Appendf(b, "\t%d\t%d\t%s\t%s\n", r.Bases, i+1, g, r.Why)
		bw.Write(b)
	}
	err = bw.Flush()
	if e := closeFn(); err == nil {
		err = e
	}
	if err != nil {
		return fail(1, err)
	}
	for st, on := range q.States {
		if on {
			fmt.Fprintf(os.Stderr, "%d× %s: %d 个区间，共 %d bp（比较的 %d bp 中）\n", q.T, figText["zh"].flip[st], n[st], bases[st], o.Union.Length)
		}
	}
	if *evid == "" || len(rows) == 0 {
		return 0
	}
	ew, cl, err := createOut(*evid, !strings.HasSuffix(*evid, ".gz"), *threads)
	if err != nil {
		return fail(1, err)
	}
	eb := bufio.NewWriterSize(ew, 1<<20)
	fmt.Fprintf(eb, "# %s evidence (complete, not sampled) for %d threshold intervals of %s\n# A: %s\n# B: %s\n", toolName, len(rows), *man, pa.String(), pb.String())
	io.WriteString(eb, evidHeader)
	ivs := make([]Region, len(rows))
	for i, r := range rows {
		ivs[i] = Region{Tid: r.Tid, Start: r.Start, End: r.End}
	}
	eo := &CompareOpts{File: bf, Regions: ivs, A: fa, B: fb, NameA: pa.String(), NameB: pb.String(), Threads: *threads, Tracks: "none", EvidOut: eb}
	err = Compare(ctx, eo)
	if e := eb.Flush(); err == nil {
		err = e
	}
	if e := cl(); err == nil {
		err = e
	}
	if err != nil {
		return fail(1, err)
	}
	fmt.Fprintf(os.Stderr, "证据: %s（%d 条记录）\n", *evid, eo.EvidTotal)
	return 0
}
