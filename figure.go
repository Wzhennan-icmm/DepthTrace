package main

// The comparison figure: depth under both policies, what each of them counts
// that the other does not, the threshold intervals and the genes, all on one
// coordinate axis, as SVG or PDF with the numbers behind it. The bin only
// sets how finely the curves are drawn: totals, threshold intervals and the
// sums of the table are per base and do not depend on it.

import (
	"bufio"
	"context"
	"errors"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"sort"
	"strings"
	"time"
)

// figArgs are the figure options shared by compare and figure.
type figArgs struct {
	formats, theme, lang string
	bin                  int64
	width, max           int
	letters              bool
}

func (f *figArgs) addFlags(fs *flag.FlagSet) {
	fs.StringVar(&f.formats, "fig", "", "同时为每个区域画对比图: svg、pdf 或 svg,pdf（A/B 深度、正负贡献、阈值区间、基因），并写出对应数值表 .tsv")
	f.addStyle(fs)
	fs.IntVar(&f.max, "figmax", 50, "最多画多少个区域的图（按阈值变化的碱基数和差值从大到小取）")
}

func (f *figArgs) addStyle(fs *flag.FlagSet) {
	fs.Int64Var(&f.bin, "figbin", 0, "图中曲线的分箱 (bp)，0 = 自动（约每像素一个）；只影响画法，不改变统计")
	fs.IntVar(&f.width, "width", 1200, "图宽（像素）")
	fs.StringVar(&f.theme, "theme", "light", "图的配色: light | dark")
	fs.StringVar(&f.lang, "lang", "zh", "图中文字: zh | en（PDF 固定为 en）")
	fs.BoolVar(&f.letters, "letters", false, "在各个分图左侧标 a、b、c（投稿用）")
}

func (f *figArgs) on() bool { return f.formats != "" }

func (f *figArgs) list() []string {
	var out []string
	for _, x := range strings.Split(strings.ToLower(f.formats), ",") {
		if x = strings.TrimSpace(x); x != "" && !contains(out, x) {
			out = append(out, x)
		}
	}
	return out
}

func (f *figArgs) check() error {
	for _, x := range f.list() {
		if x != "svg" && x != "pdf" {
			return errors.New("-fig 只能是 svg、pdf 或 svg,pdf")
		}
	}
	if f.bin < 0 || f.max < 0 {
		return errors.New("-figbin 和 -figmax 不能为负数")
	}
	f.normalize()
	return nil
}

func (f *figArgs) normalize() {
	if f.theme != "dark" {
		f.theme = "light"
	}
	if f.lang != "en" {
		f.lang = "zh"
	}
	if f.width == 0 {
		f.width = 1200
	}
	f.width = max(f.width, 400)
}

func (f *figArgs) params() map[string]any {
	return map[string]any{"formats": f.list(), "bin": f.bin, "width": f.width, "theme": f.theme, "lang": f.lang}
}

// figBin holds the per-base sums of one bin of the figure.
type figBin struct {
	s, e             int64
	sumA, sumB       uint64
	aOnly, bOnly     int64
	cntPlus, cntMins [nCauses]int64
	lost, gained     []int64
}

func (b *figBin) add(x *figBin) {
	b.e = x.e
	b.sumA += x.sumA
	b.sumB += x.sumB
	b.aOnly += x.aOnly
	b.bOnly += x.bOnly
	for c := range b.cntPlus {
		b.cntPlus[c] += x.cntPlus[c]
		b.cntMins[c] += x.cntMins[c]
	}
}

func (b *figBin) cnt() (plus, minus int64) {
	for c := range b.cntPlus {
		plus += b.cntPlus[c]
		minus += b.cntMins[c]
	}
	return
}

type figData struct {
	chrom   string
	r       Region
	bin     int64
	bins    []figBin
	thr     []int
	flips   [][]flipRun
	tot     cmpTotals
	reasons []reasonRow
	genes   []int
	targets []Region // compared regions of the manifest, when the view shows more than one of them
	check   *exceedAt
	two     bool      // two files instead of two policies
	names   [2]string // legend of the curves, instead of the policies
}

const maxFigBins = 200_000

// computeCompareFigure recomputes one region under both policies.
func computeCompareFigure(ctx context.Context, bf *BamFile, r Region, fa, fb Filter, thr []int, an *Annotation, bin int64, width, threads int, prog *Progress) (*figData, error) {
	if bin <= 0 {
		bin = niceBinGo(float64(r.End-r.Start) / plotWidth(width))
	}
	if n := (r.End - r.Start) / bin; n > maxFigBins {
		return nil, fmt.Errorf("分箱太小：%s 会有 %d 个分箱（最多 %d），请加大 -figbin", fmtBpG(float64(r.End-r.Start)), n, maxFigBins)
	}
	d := &figData{chrom: bf.Refs[r.Tid].Name, r: r, bin: bin, thr: thr, flips: make([][]flipRun, len(thr))}
	o := &CompareOpts{File: bf, Regions: []Region{r}, Window: bin, A: fa, B: fb, Thresholds: thr, Threads: threads, Tracks: "none", Prog: prog,
		FlipAll: true, FlipOut: func(k int, x *flipRun) error { d.flips[k] = append(d.flips[k], *x); return nil }}
	if err := Compare(ctx, o); err != nil {
		return nil, err
	}
	d.bins = make([]figBin, len(o.Intervals))
	for i, iv := range o.Intervals {
		b := &d.bins[i]
		*b = figBin{s: iv.Start, e: iv.End, sumA: iv.sumA, sumB: iv.sumB, aOnly: iv.aOnly, bOnly: iv.bOnly, lost: iv.lost, gained: iv.gained}
		for c := 0; c < nCauses; c++ {
			if x := iv.reasons[uint64(kindCause)<<32|uint64(1<<c)]; x != nil {
				b.cntPlus[c], b.cntMins[c] = x.plus, x.minus
			}
		}
	}
	d.tot, d.reasons = o.Union, reasonTable(o.Union.Reasons)
	if an != nil {
		d.genes = an.GenesIn(d.chrom, r.Start, r.End)
	}
	return d, nil
}

// writeFigTable writes the numbers of a figure: one row per bin, sums per
// base. Any bin gives the same column totals.
func writeFigTable(path string, d *figData) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	hw := newHashWriter(f)
	setDigest(path, hw)
	bw := bufio.NewWriterSize(hw, 1<<18)
	t := &d.tot
	fmt.Fprintf(bw, "# %s:%d-%d (1-based), bin %d bp; every column is a sum over the bases of the bin (0-based, half-open), so the totals do not depend on the bin\n", d.chrom, d.r.Start+1, d.r.End, d.bin)
	fmt.Fprintf(bw, "# totals: A_sum %d, B_sum %d, plus %d, minus %d, net %d; plus = read-bases counted under A only, minus = under B only\n", t.SumA, t.SumB, t.Plus, t.Minus, int64(t.SumA)-int64(t.SumB))
	fmt.Fprint(bw, "#chrom\tstart\tend\tlength\tA_sum\tB_sum\tdelta_sum\tA_mean\tB_mean\tplus\tminus\tA_only\tB_only")
	for _, c := range causeNames {
		fmt.Fprintf(bw, "\t%s_plus\t%s_minus", c, c)
	}
	for _, T := range d.thr {
		fmt.Fprintf(bw, "\tnewly_below_%d\tnewly_above_%d", T, T)
	}
	fmt.Fprintln(bw)
	for i := range d.bins {
		b := &d.bins[i]
		p, m := b.cnt()
		L := float64(b.e - b.s)
		fmt.Fprintf(bw, "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%d", d.chrom, b.s, b.e, b.e-b.s, b.sumA, b.sumB, int64(b.sumA)-int64(b.sumB),
			f3(float64(b.sumA)/L), f3(float64(b.sumB)/L), b.aOnly+p, b.bOnly+m, b.aOnly, b.bOnly)
		for c := range b.cntPlus {
			fmt.Fprintf(bw, "\t%d\t%d", b.cntPlus[c], b.cntMins[c])
		}
		for k := range d.thr {
			fmt.Fprintf(bw, "\t%d\t%d", b.lost[k], b.gained[k])
		}
		fmt.Fprintln(bw)
	}
	if err := bw.Flush(); err != nil {
		f.Close()
		return err
	}
	return f.Close()
}

// ---------------------------------------------------------------- drawing

type figLabels struct {
	depth, contrib, aOnly, bOnly, cnt, net, states, targets, readBases string
	flip                                                               [4]string
	why, only1, only2                                                  string
}

var figText = map[string]figLabels{
	"zh": {"深度", "正负贡献", "只在 A 计数的 reads", "只在 B 计数的 reads", "两边都计数、计入位置不同", "净差 A−B", "阈值区间", "比较的区域", " read-bases",
		[4]string{"持续低覆盖", "新下穿", "新上穿", "持续达标"}, "主要原因: ", "只在 A 的此处计入", "只在 B 的此处计入"},
	"en": {"Depth", "Contributions", "reads counted under A only", "reads counted under B only", "counted by both, at different positions", "net A − B", "Threshold intervals", "Compared regions", " read-bases",
		[4]string{"always low", "newly below", "newly above", "always sufficient"}, "main reasons: ", "counted here in A only", "counted here in B only"},
}

var reasonZh = map[string]string{"moved": "位置改变", "realigned": "CIGAR 改变", "filter_changed": "过滤结果不同", "mate_changed": "配对另一端变化",
	"extra_alignment": "多出的补充/次要比对", "only_in_1": "只在 A 中有", "only_in_2": "只在 B 中有", "unmapped_in_1": "在 A 中未比对", "unmapped_in_2": "在 B 中未比对",
	"not_in_region": "另一文件区域内没有", "ambiguous": "多解", "unmapped": "未比对", "secondary": "次要比对", "supplementary": "补充比对", "duplicate": "重复", "qcfail": "QC 失败",
	"flag_other": "其他 FLAG", "flag_missing": "缺少要求的 FLAG", "mapq": "MAPQ 不足", "mapq255": "MAPQ=255", "multimap": "多重比对",
	"identity": "一致度不足", "identity_unknown": "一致度未知", "short": "比对过短", "base_quality_unknown": "无碱基质量",
	"count_deletions": "缺失是否计入", "base_quality": "碱基质量", "mate_overlap": "配对重叠", "mate_transfer": "重叠在两端间转移"}

var reasonEn = map[string]string{"mapq": "low MAPQ", "mapq255": "MAPQ 255", "qcfail": "QC fail", "flag_other": "other flags", "flag_missing": "missing flags",
	"multimap": "multi-mapped", "identity": "low identity", "identity_unknown": "unknown identity", "short": "short alignment",
	"base_quality_unknown": "no base qualities", "count_deletions": "deletions counted or not", "mate_transfer": "overlap moved between mates"}

func reasonLabel(tokens, lang string) string {
	parts := strings.Split(tokens, "+")
	for i, p := range parts {
		if lang == "zh" {
			if z, ok := reasonZh[p]; ok {
				parts[i] = z
			}
		} else if e, ok := reasonEn[p]; ok {
			parts[i] = e
		} else {
			parts[i] = strings.ReplaceAll(p, "_", " ")
		}
	}
	return strings.Join(parts, " + ")
}

// policyText is the rule in words; PDF figures use the English form.
func policyText(p Policy, lang string) string {
	if lang == "zh" {
		return p.String()
	}
	var parts []string
	add := func(on bool, s string) {
		if on {
			parts = append(parts, s)
		}
	}
	add(p.ExcludeFlags != 1796, fmt.Sprintf("exclude flags %d", p.ExcludeFlags))
	add(p.RequireFlags != 0, fmt.Sprintf("require flags %d", p.RequireFlags))
	add(p.MinMapQ > 0, fmt.Sprintf("MAPQ≥%d", p.MinMapQ))
	add(p.MapQ255 == "drop", "drop MAPQ 255")
	add(p.Unique, "unique")
	add(p.Primary, "primary")
	add(p.MinIdentity > 0, fmt.Sprintf("identity≥%g", p.MinIdentity))
	add(p.IdentityUnknown == "drop", "drop unknown identity")
	add(p.MinAlignedLength > 0, fmt.Sprintf("aligned≥%d", p.MinAlignedLength))
	add(p.CountDeletions, "deletions counted")
	add(p.MateOverlapOnce && p.MateOverlapRule != "first", "mate overlap once")
	add(p.MateOverlapOnce && p.MateOverlapRule == "first", "mate overlap: first mate only")
	add(p.MinBaseQuality > 0, fmt.Sprintf("base quality≥%d", p.MinBaseQuality))
	add(p.BaseQualUnknown == "drop", "drop reads without qualities")
	add(p.BaseQualUnknown == "noseq", "drop reads without sequence")
	if len(parts) == 0 {
		return "default policy"
	}
	return strings.Join(parts, ", ")
}

// axisRange picks round ticks for [-lo, hi] (both >= 0) with about n steps.
func axisRange(lo, hi float64, n int) (ticks []float64, bottom, top float64) {
	if hi+lo <= 0 {
		hi = 1
	}
	step := niceStepG((hi + lo) / float64(n))
	bottom, top = -math.Ceil(lo/step-1e-9)*step, math.Ceil(hi/step-1e-9)*step
	for v := bottom; v <= top+step*1e-6; v += step {
		ticks = append(ticks, math.Round(v/step)*step)
	}
	return ticks, bottom, top
}

// signedTick is the number of a scale that goes both ways.
func (p *page) signedTick(v float64) string {
	switch {
	case v > 0:
		return "+" + fmtCompactG(v)
	case v < 0:
		return "−" + fmtCompactG(-v)
	}
	return "0"
}

// steps is a curve of values that hold from a to b.
type stepPoint struct{ a, b, v float64 }

func stepLine(s []stepPoint, Y func(float64) float64) []pathOp {
	out := make([]pathOp, 0, 2*len(s))
	for i, x := range s {
		op := byte('L')
		if i == 0 {
			op = 'M'
		}
		out = append(out, pathOp{op, x.a, Y(x.v)}, pathOp{'L', x.b, Y(x.v)})
	}
	return out
}

// equalLine is the curve of a where b is the same.
func equalLine(a, b []stepPoint, Y func(float64) float64) (out []pathOp) {
	pen := false
	for i, x := range a {
		if x.v != b[i].v {
			pen = false
			continue
		}
		op := byte('L')
		if !pen {
			op, pen = 'M', true
		}
		out = append(out, pathOp{op, x.a, Y(x.v)}, pathOp{'L', x.b, Y(x.v)})
	}
	return out
}

// between is the area from lo up to hi, where hi is higher, in as few pieces
// as possible.
func between(lo, hi []stepPoint, Y func(float64) float64) (out []pathOp) {
	for i := 0; i < len(hi); {
		if hi[i].v <= lo[i].v {
			i++
			continue
		}
		k := i
		for k < len(hi) && hi[k].v > lo[k].v {
			k++
		}
		n := len(out)
		for q := i; q < k; q++ {
			out = append(out, pathOp{'L', hi[q].a, Y(hi[q].v)}, pathOp{'L', hi[q].b, Y(hi[q].v)})
		}
		out[n].op = 'M'
		for q := k - 1; q >= i; q-- {
			out = append(out, pathOp{'L', lo[q].b, Y(lo[q].v)}, pathOp{'L', lo[q].a, Y(lo[q].v)})
		}
		out = append(out, pathOp{op: 'Z'})
		i = k
	}
	return out
}

// renderCompareFigure draws the figure: SVG or PDF. caption is the text
// below it.
func renderCompareFigure(d *figData, an *Annotation, pa, pb Policy, f *figArgs, caption, format string) []byte {
	p := newPage(format, f.theme, f.lang, float64(f.width))
	p.letters = f.letters
	p.view(d.chrom, d.r.Start, d.r.End)
	cv, th, pal := p.cv, p.th, figPal[f.theme]
	tx, gx := figText[p.lang], plotText[p.lang]
	X0, X1 := p.X0, p.X1
	// draw at most two bins per pixel; the table keeps them all
	bins := d.bins
	if K := int(math.Ceil(float64(len(bins)) / (2 * (X1 - X0)))); K > 1 {
		var g []figBin
		for i := 0; i < len(bins); i += K {
			b := bins[i]
			for k := i + 1; k < min(i+K, len(bins)); k++ {
				b.add(&bins[k])
			}
			g = append(g, b)
		}
		bins = g
	}
	// means per base of the bins
	curve := func(v func(b *figBin) int64) []stepPoint {
		out := make([]stepPoint, len(bins))
		for i := range bins {
			b := &bins[i]
			out[i] = stepPoint{p.px(float64(b.s)), p.px(float64(b.e)), float64(v(b)) / float64(b.e-b.s)}
		}
		return out
	}
	highest := func(s ...[]stepPoint) (m float64) {
		for _, c := range s {
			for _, x := range c {
				m = math.Max(m, x.v)
			}
		}
		return m
	}
	name := d.r.Name
	p.title(name)

	// --- depth under A and B
	t := &d.tot
	L := float64(max(t.Length, 1))
	A, B := curve(func(b *figBin) int64 { return int64(b.sumA) }), curve(func(b *figBin) int64 { return int64(b.sumB) })
	low := make([]stepPoint, len(A)) // what both have
	for i := range A {
		low[i] = A[i]
		low[i].v = math.Min(A[i].v, B[i].v)
	}
	mx := highest(A, B)
	for _, T := range d.thr { // the thresholds stay in view unless far above the data
		if v := float64(T); v <= mx*2 {
			mx = math.Max(mx, v)
		}
	}
	const hDepth, hContrib = 160.0, 120.0
	hy := p.head()
	for i, x := range []struct {
		col, name string
		p         Policy
		m         float64
	}{{pal.a, "A", pa, float64(t.SumA) / L}, {pal.b, "B", pb, float64(t.SumB) / L}} {
		if i == 1 {
			hy += 16
			p.y += 16
		}
		cv.path([]pathOp{{'M', X0, hy}, {'L', X0 + 13, hy}}, "", 0, x.col, 1, 2)
		s := policyText(x.p, p.lang)
		if d.names[i] != "" {
			s = d.names[i]
		}
		x := p.headText(X0+19, hy, x.name, fmt.Sprintf("%s · %s %s×", s, gx.mean, fmtDepthG(x.m)))
		if same := p.tr("灰线：两者相同", "grey line: both the same"); i == 1 && x+20+keyWidth(same) < p.W {
			p.keyLine(x+20, hy, th.ink2, 2, same)
		}
	}
	y0 := p.y
	ticks, _, top := axisRange(0, mx, 4)
	Y := func(v float64) float64 { return y0 + hDepth - v/top*hDepth }
	p.panel("depth", "A, B", y0, hDepth, 0, top)
	p.scale(y0, hDepth, ticks, Y, fmtCompactG, p.tr("深度 (×)", "Depth (×)"))
	cv.clip(X0, y0-1, X1-X0, hDepth+2)
	zero := make([]stepPoint, len(A))
	for i := range zero {
		zero[i] = stepPoint{A[i].a, A[i].b, 0}
	}
	cv.path(between(zero, low, Y), th.ink2, 0.10, "", 0, 0)
	cv.path(between(low, A, Y), pal.a, 0.22, "", 0, 0) // where A has more
	cv.path(between(low, B, Y), pal.b, 0.22, "", 0, 0)
	cv.path(stepLine(A, Y), "", 0, pal.a, 1, lwCurve)
	cv.path(stepLine(B, Y), "", 0, pal.b, 1, lwCurve)
	cv.path(equalLine(A, B, Y), "", 0, th.ink2, 1, lwCurve+0.1)
	cv.unclip()
	p.thresholds(d.thr, top, Y)
	cv.close()
	p.y += hDepth + pGap

	// --- contributions: above zero counted under A only, below under B only
	aOnly, bOnly := curve(func(b *figBin) int64 { return b.aOnly }), curve(func(b *figBin) int64 { return -b.bOnly })
	plus := curve(func(b *figBin) int64 { x, _ := b.cnt(); return b.aOnly + x })
	minus := curve(func(b *figBin) int64 { _, x := b.cnt(); return -b.bOnly - x })
	net := curve(func(b *figBin) int64 { return int64(b.sumA) - int64(b.sumB) })
	hm := 0.0
	for _, x := range minus {
		hm = math.Max(hm, -x.v)
	}
	hy = p.head()
	s := fmt.Sprintf("+%s / −%s%s · %s %s", fmtIntG(float64(t.Plus)), fmtIntG(float64(t.Minus)), tx.readBases, tx.net, signedInt(int64(t.SumA)-int64(t.SumB)))
	if why := topReasons(d.reasons, p.lang); why != "" {
		s += " · " + tx.why + why
	}
	p.headText(X0, hy, tx.contrib, s)
	hy += 16
	p.y += 16
	hx := X0
	if d.two {
		hx = p.keyBox(hx, hy, pal.a, 1, tx.only1)
		hx = p.keyBox(hx, hy, pal.b, 1, tx.only2)
	} else {
		hx = p.keyBox(hx, hy, pal.a, 1, tx.aOnly)
		hx = p.keyBox(hx, hy, pal.b, 1, tx.bOnly)
		if w := keyWidth(tx.cnt) + keyWidth(tx.net); hx+w > p.W-8 && hx > X0 { // narrow figures
			hx = X0
			hy += 16
			p.y += 16
		}
		hx = p.keyBox(hx, hy, pal.cnt, 1, tx.cnt)
	}
	p.keyLine(hx, hy, th.ink, 1.2, tx.net)
	y0 = p.y
	ct, lo, hi := axisRange(hm, highest(plus), 3)
	YC := func(v float64) float64 { return y0 + (hi-v)/(hi-lo)*hContrib }
	p.panel("contributions", "A-B", y0, hContrib, lo, hi)
	p.scale(y0, hContrib, ct, YC, p.signedTick, p.tr("深度差 (×)", "Difference (×)"))
	cv.clip(X0, y0-1, X1-X0, hContrib+2)
	cv.path(between(zero, aOnly, YC), pal.a, 0.8, "", 0, 0)
	cv.path(between(aOnly, plus, YC), pal.cnt, 0.8, "", 0, 0)
	cv.path(between(bOnly, zero, YC), pal.b, 0.8, "", 0, 0)
	cv.path(between(minus, bOnly, YC), pal.cnt, 0.8, "", 0, 0)
	cv.path(stepLine(net, YC), "", 0, th.ink, 1, 0.9)
	cv.unclip()
	cv.close()
	p.y += hContrib + pGap

	// --- threshold intervals (per base, not per bin)
	if len(d.thr) > 0 {
		p.states(d.thr, d.flips, tx, pal)
	}
	if len(d.targets) > 0 {
		cv.open("targets")
		p.headText(X0, p.head(), tx.targets, "")
		for _, r := range d.targets {
			a, b := p.px(float64(max(r.Start, d.r.Start))), p.px(float64(min(r.End, d.r.End)))
			cv.round(a, p.y, math.Max(b-a, 1), 7, 2, th.ink2, 0.8)
		}
		cv.close()
		p.y += 8 + pGap
	}
	p.genes(an, d.genes, "")
	p.xAxis()
	p.caption(caption)
	return p.finish()
}

// stateOrder is the order of the legend, and the reverse of the order in
// which the states are drawn: what changes is on top.
var stateOrder = []int{stBelow, stAbove, stLow, stOK}

// stateRow draws the states of one threshold in a row from y0 on. Their
// height backs up the colour.
func (p *page) stateRow(runs []flipRun, y0, h float64, pal figColors) {
	cols := [4]string{stLow: pal.low, stBelow: pal.below, stAbove: pal.above, stOK: pal.ok}
	p.cv.clip(p.X0, y0, p.X1-p.X0, h)
	for i := len(stateOrder) - 1; i >= 0; i-- {
		st := stateOrder[i]
		k := map[int]float64{stOK: 0.3, stLow: 0.6}[st]
		if k == 0 {
			k = 1
		}
		p.cv.path(flipPath(runs, st, p.px, y0+h*(1-k)/2, h*k), cols[st], 1, "", 0, 0)
	}
	p.cv.unclip()
}

// states draws the threshold intervals of a comparison, a row for each
// threshold.
func (p *page) states(thr []int, flips [][]flipRun, tx figLabels, pal figColors) {
	const rowH = 17.0
	order := make([]int, len(thr)) // the highest first, as in the panel of the depth
	for i := range order {
		order[i] = i
	}
	sort.SliceStable(order, func(i, j int) bool { return thr[order[i]] > thr[order[j]] })
	p.cv.open("thresholds")
	hy := p.head()
	hx := p.headText(p.X0, hy, tx.states, "") + 14
	cols := [4]string{stLow: pal.low, stBelow: pal.below, stAbove: pal.above, stOK: pal.ok}
	for _, st := range stateOrder {
		lab := tx.flip[st]
		if len(thr) == 1 {
			lab += " " + fmtIntG(float64(flipBases(flips[0], st))) + " bp"
		}
		room := p.W - 6
		if len(thr) > 1 {
			room -= 100
		}
		if hx+keyWidth(lab)-14 > room && hx > p.X0 { // narrow figures: another line
			hx = p.X0
			hy += 16
			p.y += 16
		}
		hx = p.keyBox(hx, hy, cols[st], 1, lab)
	}
	if len(thr) > 1 { // bases newly below and newly above
		p.cv.text(p.W-6, hy, p.tr("新下穿 / 新上穿 (bp)", "below / above (bp)"), fzNote, fRegular, p.th.ink2, 'r', 'm')
	}
	for i, k := range order {
		y := p.y + rowH*float64(i)
		p.cv.text(p.X0-7, y+6, fmt.Sprintf("%d×", thr[k]), fzTick, fRegular, p.th.ink2, 'r', 'm')
		if len(thr) > 1 {
			p.cv.text(p.W-6, y+6, fmtCompactG(float64(flipBases(flips[k], stBelow)))+" / "+fmtCompactG(float64(flipBases(flips[k], stAbove))), fzNote, fRegular, p.th.ink2, 'r', 'm')
		}
		p.stateRow(flips[k], y, 12, pal)
	}
	p.cv.close()
	p.y += rowH*float64(len(thr)) - 5 + pGap
}

func signedInt(v int64) string {
	switch {
	case v > 0:
		return "+" + fmtIntG(float64(v))
	case v < 0:
		return "−" + fmtIntG(float64(-v))
	}
	return "0"
}

func flipBases(runs []flipRun, st int) (n int64) {
	for i := range runs {
		if runs[i].State == st {
			n += runs[i].End - runs[i].Start
		}
	}
	return n
}

// flipPath joins the runs of one state into one path; runs that touch at
// the pixel level are drawn as one block, narrow ones at least 0.75 px wide.
func flipPath(runs []flipRun, st int, g2px func(float64) float64, y, h float64) []pathOp {
	var p []pathOp
	xa, xb, open := 0.0, 0.0, false
	flush := func() {
		if open {
			p = append(p, pathOp{'M', xa, y}, pathOp{'L', xb, y}, pathOp{'L', xb, y + h}, pathOp{'L', xa, y + h}, pathOp{op: 'Z'})
		}
	}
	for i := range runs {
		if runs[i].State != st {
			continue
		}
		a, b := g2px(float64(runs[i].Start)), g2px(float64(runs[i].End))
		b = math.Max(b, a+0.75)
		if open && a <= xb+0.1 {
			xb = math.Max(xb, b)
			continue
		}
		flush()
		xa, xb, open = a, b, true
	}
	flush()
	return p
}

// topReasons names the largest exclusive reasons with their share of the
// read-bases that differ.
func topReasons(rows []reasonRow, lang string) string {
	var all int64
	m := map[string]int64{}
	var keys []string
	for _, r := range rows {
		if strings.HasSuffix(r.Kind, "_any") {
			continue
		}
		if m[r.Reasons] == 0 {
			keys = append(keys, r.Reasons)
		}
		m[r.Reasons] += r.Plus + r.Minus
		all += r.Plus + r.Minus
	}
	if all == 0 {
		return ""
	}
	sort.SliceStable(keys, func(i, j int) bool { return m[keys[i]] > m[keys[j]] })
	var out []string
	for i, k := range keys {
		share := 100 * float64(m[k]) / float64(all)
		if i == 3 || share < 0.5 {
			break
		}
		out = append(out, fmt.Sprintf("%s %.0f%%", reasonLabel(k, lang), share))
	}
	sep := "、"
	if lang == "en" {
		sep = ", "
	}
	return strings.Join(out, sep)
}

// compareCaption says how the numbers of the figure were made.
func compareCaption(d *figData, lang string) string {
	bin := fmtBpG(float64(d.bin))
	if lang == "en" {
		return fmt.Sprintf("curves averaged over %s · totals and threshold intervals per base · %s %s", bin, appName, version)
	}
	return fmt.Sprintf("曲线按 %s 取均值 · 合计与阈值区间逐碱基计算 · %s %s", bin, appName, version)
}

// ---------------------------------------------------------------- files

// writeCompareFigure writes one region's figure (each format), its table
// and, with flips, its threshold intervals; base has no extension.
func writeCompareFigure(ctx context.Context, bf *BamFile, r Region, pa, pb Policy, fa, fb Filter, thr []int, an *Annotation, targets []Region, f *figArgs, formats []string, base string, flips bool, threads int) ([]string, error) {
	d, err := computeCompareFigure(ctx, bf, r, fa, fb, thr, an, f.bin, f.width, threads, nil)
	if err != nil {
		return nil, err
	}
	d.targets = targets
	var out []string
	for _, ext := range formats {
		lang := f.lang
		if ext == "pdf" {
			lang = "en"
		}
		p := base + "." + ext
		if err := os.WriteFile(p, renderCompareFigure(d, an, pa, pb, f, compareCaption(d, lang), ext), 0o644); err != nil {
			return nil, err
		}
		out = append(out, p)
	}
	p := base + ".tsv"
	if err := writeFigTable(p, d); err != nil {
		return nil, err
	}
	out = append(out, p)
	if !flips {
		return out, nil
	}
	for k, T := range thr {
		p := fmt.Sprintf("%s.threshold_%d.bed", base, T)
		w, err := os.Create(p)
		if err != nil {
			return nil, err
		}
		hw := newHashWriter(w)
		setDigest(p, hw)
		bw := bufio.NewWriter(hw)
		flipHeader(bw, T, an != nil)
		for i := range d.flips[k] {
			b := appendFlipRow(nil, d.chrom, &d.flips[k][i])
			if an != nil {
				b = append(b, '\t')
				b = append(b, geneNames(an, d.chrom, d.flips[k][i].Start, d.flips[k][i].End)...)
			}
			bw.Write(append(b, '\n'))
		}
		err = bw.Flush()
		if e := w.Close(); err == nil {
			err = e
		}
		if err != nil {
			return nil, err
		}
		out = append(out, p)
	}
	return out, nil
}

// compareFigures draws the regions of a comparison into its directory; of
// many regions, those that change most.
func compareFigures(ctx context.Context, j *compareJob, o *CompareOpts, dir string, threads int) ([]string, error) {
	idx := make([]int, len(j.regions))
	for i := range idx {
		idx[i] = i
	}
	if j.fig.max > 0 && len(idx) > j.fig.max {
		idx = topRegions(o, j.fig.max)
		fmt.Fprintf(os.Stderr, "提示: 共 %d 个区域，只画变化最大的 %d 个（-figmax 可调整）\n", len(j.regions), len(idx))
	}
	var out []string
	for _, i := range idx {
		r := j.regions[i]
		base := "figure"
		if len(j.regions) > 1 {
			name := r.Name
			if name == "" || strings.Contains(name, ":") {
				name = fmt.Sprintf("%s_%d-%d", j.bf.Refs[r.Tid].Name, r.Start+1, r.End)
			}
			base = fmt.Sprintf("figure_%03d_%s", i+1, safeName(name))
		}
		files, err := writeCompareFigure(ctx, j.bf, r, j.pa, j.pb, j.fa, j.fb, j.thr, j.annot, nil, &j.fig, j.fig.list(), filepath.Join(dir, base), false, threads)
		if err != nil {
			return nil, err
		}
		out = append(out, files...)
	}
	return out, nil
}

// topRegions ranks the regions by threshold changes, then by the read-bases
// counted differently, and returns the n first in their original order.
func topRegions(o *CompareOpts, n int) []int {
	type score struct{ flips, bases int64 }
	sc := make([]score, len(o.Regions))
	for _, iv := range o.Intervals {
		x := &sc[iv.Region-1]
		for k := range iv.lost {
			x.flips += iv.lost[k] + iv.gained[k]
		}
		x.bases += abs64(int64(iv.sumA) - int64(iv.sumB))
	}
	return topBy(len(sc), n, func(i int) int64 { return sc[i].flips }, func(i int) int64 { return sc[i].bases })
}

// topBy returns the n of total items with the highest keys (later keys break
// ties), in their original order.
func topBy(total, n int, keys ...func(i int) int64) []int {
	idx := make([]int, total)
	for i := range idx {
		idx[i] = i
	}
	sort.SliceStable(idx, func(a, b int) bool {
		for _, key := range keys {
			if x, y := key(idx[a]), key(idx[b]); x != y {
				return x > y
			}
		}
		return false
	})
	idx = idx[:min(n, total)]
	sort.Ints(idx)
	return idx
}

func runFigure(args []string) int {
	fs := flag.NewFlagSet("figure", flag.ExitOnError)
	man := fs.String("manifest", "", "compare 或查看器导出的 manifest.json：从中取输入、两套规则、区域和阈值")
	var regs multiFlag
	fs.Var(&regs, "R", "要画的区域（可多次；默认为清单中的各区域）")
	fs.Var(&regs, "region", "同 -R")
	gff := fs.String("g", "", "基因注释 GFF3/GTF/BED：画基因轨道")
	genes := fs.String("G", "", "按基因出图：基因名/ID，逗号分隔，或 @文件；需要 -g")
	thrS := fs.String("T", "", "覆盖阈值（可逗号分隔多个；默认用清单里的）")
	out := fs.String("o", "", "输出：单张图可写 x.svg / x.pdf；多张图时为目录（默认为清单所在目录下的 figures/）")
	fs.StringVar(out, "out", "", "同 -o")
	format := fs.String("format", "", "svg、pdf 或 svg,pdf（默认按 -o 的扩展名，否则 svg）")
	var f figArgs
	f.addStyle(fs)
	fs.IntVar(&f.max, "max", 50, "清单区域很多时最多画多少个（按阈值变化从大到小取）")
	addRefFlag(fs)
	threads := addThreadsFlag(fs)
	addIndexFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace figure -manifest review/manifest.json [-R chr1:1M-1.2M | -G 基因 -g 注释.gff] [-o fig.svg] [选项]")
		fmt.Fprintln(os.Stderr, "按清单中的两套规则画对比图：A/B 深度、正负贡献、阈值区间和基因同一坐标；另写出图的数值表 .tsv 和阈值区间 .bed。")
		fs.PrintDefaults()
	}
	localize(fs, "figure")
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
	m, err := readManifest(*man)
	if err != nil {
		return fail(2, err)
	}
	lo := strings.ToLower(*out)
	single := strings.HasSuffix(lo, ".svg") || strings.HasSuffix(lo, ".pdf")
	f.formats = *format
	if f.formats == "" {
		f.formats = "svg"
		if single {
			f.formats = lo[len(lo)-3:]
		}
	}
	if err := f.check(); err != nil {
		return fail(2, errors.New(strings.ReplaceAll(err.Error(), "-fig ", "-format ")))
	}
	a, err := argsFromManifest(m)
	if err != nil {
		return fail(2, err)
	}
	if *thrS != "" {
		a.thr = *thrS
	}
	thr, err := parseThresholds(a.thr)
	if err != nil {
		return fail(2, err)
	}
	var an *Annotation
	if *gff == "" {
		if *genes != "" {
			return fail(2, errors.New("-G 需要用 -g 指定注释文件"))
		}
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
	targets, err := a.regionList(bf, nil)
	if err != nil {
		return fail(1, err)
	}
	b := &compareArgs{regions: regs, genes: *genes, feature: "gene"}
	views, err := b.regionList(bf, an)
	if err != nil {
		return fail(2, err)
	}
	ctx, cancel := signalContext()
	defer cancel()
	t0 := time.Now()
	given := len(views) > 0
	if !given {
		views = targets
		if f.max > 0 && len(views) > f.max {
			o := &CompareOpts{File: bf, Regions: views, A: fa, B: fb, Thresholds: thr, Threads: *threads, Tracks: "none"}
			if err := Compare(ctx, o); err != nil {
				return fail(1, err)
			}
			idx := topRegions(o, f.max)
			fmt.Fprintf(os.Stderr, "提示: 共 %d 个区域，只画变化最大的 %d 个（-max 可调整）\n", len(views), len(idx))
			var v []Region
			for _, i := range idx {
				v = append(v, views[i])
			}
			views = v
		}
	}
	if single && len(views) > 1 {
		return fail(2, fmt.Errorf("有 %d 个区域要画，-o 应为目录", len(views)))
	}
	dir := *out
	if !single {
		if dir == "" {
			dir = filepath.Join(filepath.Dir(*man), "figures")
		}
		if err := os.MkdirAll(dir, 0o755); err != nil {
			return fail(1, err)
		}
	}
	pa, pb := m.Policies["A"], m.Policies["B"]
	for i, r := range views {
		base := strings.TrimSuffix(*out, filepath.Ext(*out))
		if !single {
			name := r.Name
			if name == "" || strings.Contains(name, ":") {
				name = fmt.Sprintf("%s_%d-%d", bf.Refs[r.Tid].Name, r.Start+1, r.End)
			}
			base = filepath.Join(dir, safeName(name))
			if len(views) > 1 {
				base = filepath.Join(dir, fmt.Sprintf("%03d_%s", i+1, safeName(name)))
			}
		}
		// the compared regions are shown when the view is not simply one of them
		var tg []Region
		if given {
			for _, x := range targets {
				if x.Tid == r.Tid && x.Start < r.End && x.End > r.Start && (x.Start > r.Start || x.End < r.End) {
					tg = append(tg, x)
				}
			}
		}
		files, err := writeCompareFigure(ctx, bf, r, pa, pb, fa, fb, thr, an, tg, &f, f.list(), base, true, *threads)
		if err != nil {
			return fail(1, err)
		}
		fmt.Fprintf(os.Stderr, "[%d/%d] %s\n", i+1, len(views), strings.Join(files, "  "))
	}
	fmt.Fprintf(os.Stderr, "完成，共 %d 张图，用时 %.2fs\n", len(views), time.Since(t0).Seconds())
	return 0
}
