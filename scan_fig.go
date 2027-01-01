package main

// The figure of a rule scan: the depth under every rule with the band
// between the lowest and the highest, and below it one row per rule that
// shows where the rule stands on the other side of the threshold than the
// base rule.

import (
	"bufio"
	"context"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strings"
)

type scanFig struct {
	chrom    string
	r        Region
	bin      int64
	lens     []int64
	lo, hi   []uint64      // per bin: sums of the lowest and highest depth
	sum      [][]uint64    // per rule, per bin
	flips    [][][]flipRun // per threshold, per rule: against the base
	total    []uint64
	lowT, hT uint64
	genes    []int
}

// joinFlips appends runs that continue dst.
func joinFlips(dst, src []flipRun) []flipRun {
	if len(src) == 0 {
		return dst
	}
	if k := len(dst) - 1; k >= 0 && dst[k].End == src[0].Start && dst[k].State == src[0].State {
		dst[k].End = src[0].End
		src = src[1:]
	}
	return append(dst, src...)
}

func (j *scanJob) computeFigure(ctx context.Context, r Region, threads int) (*scanFig, error) {
	bin := j.fig.bin
	if bin <= 0 {
		bin = niceBinGo(float64(r.End-r.Start) / plotWidth(j.fig.width))
	}
	if n := (r.End - r.Start) / bin; n > maxFigBins {
		return nil, fmt.Errorf("分箱太小：%s 会有 %d 个分箱（最多 %d），请加大 -figbin", fmtBpG(float64(r.End-r.Start)), n, maxFigBins)
	}
	b0 := r.Start / bin
	nb := int((r.End-1)/bin - b0 + 1)
	nr, nt := len(j.rules), len(j.thr)
	mk := func() *scanFig {
		f := &scanFig{lens: make([]int64, nb), lo: make([]uint64, nb), hi: make([]uint64, nb), sum: make([][]uint64, nr), flips: make([][][]flipRun, nt)}
		for i := range f.sum {
			f.sum[i] = make([]uint64, nb)
		}
		for k := range f.flips {
			f.flips[k] = make([][]flipRun, nr)
		}
		return f
	}
	f := mk()
	f.chrom, f.r, f.bin = j.bf.Refs[r.Tid].Name, r, bin
	fs := make([]Filter, nr)
	for i, x := range j.rules {
		fs[i] = x.F
	}
	_, err := multiDepth(ctx, []depthSource{{bf: j.bf, fs: fs}}, []Region{r}, threads, nil, func(p *depthPiece) any {
		q := mk()
		for i := 0; i < p.N; {
			b := (p.Start + int64(i)) / bin
			e := int(min((b+1)*bin-p.Start, int64(p.N)))
			k := int(b - b0)
			q.lens[k] += int64(e - i)
			for x, d := range p.D {
				q.sum[x][k] += depStat(d[i:e]).sum
			}
			for ; i < e; i++ {
				mn, mx := p.D[0][i], p.D[0][i]
				for _, d := range p.D[1:] {
					mn, mx = min(mn, d[i]), max(mx, d[i])
				}
				q.lo[k] += uint64(uint32(mn))
				q.hi[k] += uint64(uint32(mx))
			}
		}
		for k, T := range j.thr {
			for x := range p.D {
				q.flips[k][x] = appendFlips(nil, p.D[j.base], p.D[x], uint32(min(T, math.MaxInt32)), p.Tid, p.Start, true)
			}
		}
		return q
	}, func(v any) error {
		q := v.(*scanFig)
		for k := range f.lens {
			f.lens[k] += q.lens[k]
			f.lo[k] += q.lo[k]
			f.hi[k] += q.hi[k]
			for x := range f.sum {
				f.sum[x][k] += q.sum[x][k]
			}
		}
		for k := range f.flips {
			for x := range f.flips[k] {
				f.flips[k][x] = joinFlips(f.flips[k][x], q.flips[k][x])
			}
		}
		return nil
	})
	if err != nil {
		return nil, err
	}
	if j.annot != nil {
		f.genes = j.annot.GenesIn(f.chrom, r.Start, r.End)
	}
	return f, nil
}

// caption says how the numbers of the figure were made.
func (f *scanFig) caption(lang string) string {
	if lang == "en" {
		return fmt.Sprintf("curves averaged over %s · states per base · %s %s", fmtBpG(float64(f.bin)), appName, version)
	}
	return fmt.Sprintf("曲线按 %s 取均值 · 状态逐碱基计算 · %s %s", fmtBpG(float64(f.bin)), appName, version)
}

func (f *scanFig) binRange(i int) (int64, int64) {
	a := (f.r.Start/f.bin + int64(i)) * f.bin
	return max(a, f.r.Start), min(a+f.bin, f.r.End)
}

func (j *scanJob) writeFigTable(path string, f *scanFig) error {
	w, err := os.Create(path)
	if err != nil {
		return err
	}
	hw := newHashWriter(w)
	setDigest(path, hw)
	bw := bufio.NewWriterSize(hw, 1<<18)
	fmt.Fprintf(bw, "# %s:%d-%d (1-based), bin %d bp; sums over the bases of each bin (0-based, half-open); min_sum/max_sum add up the lowest/highest depth over the rules at every base\n", f.chrom, f.r.Start+1, f.r.End, f.bin)
	fmt.Fprint(bw, "#chrom\tstart\tend\tlength\tmin_sum\tmax_sum")
	for _, r := range j.rules {
		fmt.Fprintf(bw, "\t%s", r.Name)
	}
	fmt.Fprintln(bw)
	for i := range f.lens {
		a, b := f.binRange(i)
		fmt.Fprintf(bw, "%s\t%d\t%d\t%d\t%d\t%d", f.chrom, a, b, f.lens[i], f.lo[i], f.hi[i])
		for x := range j.rules {
			fmt.Fprintf(bw, "\t%d", f.sum[x][i])
		}
		fmt.Fprintln(bw)
	}
	if err := bw.Flush(); err != nil {
		w.Close()
		return err
	}
	return w.Close()
}

// renderFigure draws the depth under the base rule with the band that all
// rules span, and below it a row for every other rule: how far it is from the
// base (all rows have one scale), and the states at the thresholds.
func (j *scanJob) renderFigure(f *scanFig, caption, format string) []byte {
	p := newPage(format, j.fig.theme, j.fig.lang, float64(j.fig.width))
	p.letters = j.fig.letters
	const labelMax, colW = 140.0, 46.0
	for _, r := range j.rules {
		p.X0 = math.Max(p.X0, math.Min(textWidth(r.Name, fzText, fRegular), labelMax)+16)
	}
	p.X1 = p.W - 2*colW - 10
	p.view(f.chrom, f.r.Start, f.r.End)
	cv, th, pal, ft := p.cv, p.th, figPal[j.fig.theme], figText[p.lang]
	X0, X1 := p.X0, p.X1
	// draw at most two bins per pixel
	K := max(1, int(math.Ceil(float64(len(f.lens))/(2*(X1-X0)))))
	curve := func(v func(i int) int64) []stepPoint {
		var out []stepPoint
		for i := 0; i < len(f.lens); i += K {
			var sum, n int64
			for q := i; q < min(i+K, len(f.lens)); q++ {
				sum += v(q)
				n += f.lens[q]
			}
			a, _ := f.binRange(i)
			_, b := f.binRange(min(i+K, len(f.lens)) - 1)
			out = append(out, stepPoint{p.px(float64(a)), p.px(float64(b)), float64(sum) / float64(max(n, 1))})
		}
		return out
	}
	p.title(f.r.Name)
	base := j.rules[j.base].Name

	// --- the base rule
	lo, hi := curve(func(i int) int64 { return int64(f.lo[i]) }), curve(func(i int) int64 { return int64(f.hi[i]) })
	b0 := curve(func(i int) int64 { return int64(f.sum[j.base][i]) })
	mx, mean, n := 0.0, 0.0, int64(0)
	for _, x := range hi {
		mx = math.Max(mx, x.v)
	}
	for i := range f.lens {
		mean += float64(f.sum[j.base][i])
		n += f.lens[i]
	}
	for _, T := range j.thr {
		if v := float64(T); v <= mx*2 {
			mx = math.Max(mx, v)
		}
	}
	hy := p.head()
	hx := p.headText(X0, hy, fmt.Sprintf(p.tr("基准规则（%s）的深度", "Depth under the base rule (%s)"), base),
		fmt.Sprintf("%s %s×", plotText[p.lang].mean, fmtDepthG(mean/float64(max(n, 1)))))
	if band := p.tr("各规则的最低到最高", "lowest to highest of all rules"); hx+20+keyWidth(band) < p.W {
		p.keyBox(hx+18, hy, pal.a, 0.3, band)
	}
	const hDepth = 150.0
	y0 := p.y
	ticks, _, top := axisRange(0, mx, 4)
	Y := func(v float64) float64 { return y0 + hDepth - v/top*hDepth }
	p.panel("depth", base, y0, hDepth, 0, top)
	p.scale(y0, hDepth, ticks, Y, fmtCompactG, p.tr("深度 (×)", "Depth (×)"))
	cv.clip(X0, y0-1, X1-X0, hDepth+2)
	zero := make([]stepPoint, len(b0))
	for i := range zero {
		zero[i] = stepPoint{b0[i].a, b0[i].b, 0}
	}
	cv.path(between(zero, lo, Y), th.ink2, 0.10, "", 0, 0)
	cv.path(between(lo, hi, Y), pal.a, 0.24, "", 0, 0)
	cv.path(stepLine(b0, Y), "", 0, th.ink, 1, lwCurve)
	cv.unclip()
	p.thresholds(j.thr, top, Y)
	cv.close()
	p.y += hDepth + pGap

	// --- the other rules against it
	nT := 1 // the first threshold; others too while the figure stays short
	for nT < len(j.thr) && (nT+1)*len(j.rules) <= 40 {
		nT++
	}
	delta := make([][]stepPoint, len(j.rules))
	down, up := 0.0, 0.0
	for x := range j.rules {
		if x == j.base {
			continue
		}
		delta[x] = curve(func(i int) int64 { return int64(f.sum[x][i]) - int64(f.sum[j.base][i]) })
		for _, v := range delta[x] {
			down, up = math.Max(down, -v.v), math.Max(up, v.v)
		}
	}
	_, bot, topD := axisRange(down, up, 2)
	hRow := 26.0
	switch k := len(j.rules); {
	case k > 26:
		hRow = 9
	case k > 16:
		hRow = 14
	case k > 9:
		hRow = 20
	}
	hy = p.head()
	hx = p.headText(X0, hy, fmt.Sprintf(p.tr("各规则在 %s 处的状态，和与基准之差", "States at %s, and the difference from the base"), thrText(j.thr[:nT])), "") + 14
	less, more := p.tr("比基准少", "less than the base"), p.tr("比基准多", "more")
	full := fmt.Sprintf(p.tr("每行 %s× 到 %s×", "each row from %s× to %s×"), p.signedTick(bot), p.signedTick(topD))
	if hx+keyWidth(less)+keyWidth(more)+textWidth(full, fzText, fRegular) > X1 {
		hx = X0
		hy += 16
		p.y += 16
	}
	hx = p.keyBox(hx, hy, pal.a, 0.85, less)
	if up > 0 {
		hx = p.keyBox(hx, hy, pal.b, 0.85, more)
	}
	p.keyText(hx, hy, full)
	hy += 16
	p.y += 16
	hx = X0
	cols := [4]string{stLow: pal.low, stBelow: pal.below, stAbove: pal.above, stOK: pal.ok}
	for _, st := range stateOrder {
		hx = p.keyBox(hx, hy, cols[st], 1, ft.flip[st])
	}
	cv.text(X1+2*colW+4, hy-12, p.tr("碱基数", "bases"), fzNote, fRegular, th.ink2, 'r', 'm')
	cv.text(X1+colW+4, hy, p.tr("新下穿", "below"), fzNote, fRegular, th.ink2, 'r', 'm')
	cv.text(X1+2*colW+4, hy, p.tr("新上穿", "above"), fzNote, fRegular, th.ink2, 'r', 'm')
	const hState, stateRowH = 7.0, 10.0
	for x, r := range j.rules {
		// the states, and below them, hanging from the line of the base, the
		// difference
		y := p.y
		yD := y + stateRowH*float64(nT) - 1
		attrs := []string{"data-name", r.Name}
		if x != j.base {
			attrs = append(attrs, "data-x", fmt.Sprintf("%s %s %d %d", f2(X0), f2(X1), p.start, p.end), "data-y", fmt.Sprintf("%s %s %s %s", f2(yD+hRow), f2(yD), f2(bot), f2(topD)))
		}
		cv.open(fmt.Sprintf("rule-%d", x+1), attrs...)
		face, yName := fRegular, (y+yD+hRow*0.6)/2
		if x == j.base {
			face, yName = fBold, y+(stateRowH*float64(nT)-stateRowH+hState)/2
		}
		cv.text(X0-9, yName, clipText(r.Name, fzText, face, labelMax), fzText, face, th.ink, 'r', 'm')
		for k := 0; k < nT; k++ {
			runs := f.flips[k][x]
			p.stateRow(runs, y, hState, pal)
			if x != j.base {
				cv.text(X1+colW+4, y+hState/2, bases(flipBases(runs, stBelow)), fzNote, fRegular, th.ink, 'r', 'm')
				cv.text(X1+2*colW+4, y+hState/2, bases(flipBases(runs, stAbove)), fzNote, fRegular, th.ink, 'r', 'm')
			}
			if nT > 1 {
				cv.text(X1+5, y+hState/2, fmt.Sprintf("%d×", j.thr[k]), 8.5, fRegular, th.ink2, 'l', 'm')
			}
			y += stateRowH
		}
		if x == j.base {
			p.y = y + 7
		} else {
			YD := func(v float64) float64 { return yD + (topD-v)/(topD-bot)*hRow }
			cv.hline(X0, X1, math.Round(YD(0))+0.5, th.axis, 1, false)
			cv.clip(X0, yD-1, X1-X0, hRow+2)
			cv.path(between(delta[x], zero, YD), pal.a, 0.85, "", 0, 0)
			cv.path(between(zero, delta[x], YD), pal.b, 0.85, "", 0, 0)
			cv.unclip()
			p.y = yD + hRow + 8
		}
		cv.close()
	}
	p.y += pGap - 8
	p.genes(j.annot, f.genes, "")
	p.xAxis()
	p.caption(caption)
	return p.finish()
}

func thrText(thr []int) string {
	var s []string
	for _, T := range thr {
		s = append(s, fmt.Sprintf("%d×", T))
	}
	return strings.Join(s, ", ")
}

// bases is a number of bases for a narrow column.
func bases(n int64) string {
	if n < 1e6 {
		return fmtIntG(float64(n))
	}
	return fmtBpG(float64(n))
}

func (j *scanJob) figures(ctx context.Context, res *scanResult, dir string, threads int) ([]string, error) {
	idx := make([]int, len(j.regions))
	for i := range idx {
		idx[i] = i
	}
	if j.fig.max > 0 && len(idx) > j.fig.max {
		// the regions where the answer depends on the rule most
		idx = topBy(len(idx), j.fig.max, func(i int) int64 {
			x := res.ivs[i]
			var n int64
			for k := range j.thr {
				n += x.iv.End - x.iv.Start - x.all[k] - x.none[k]
			}
			return n
		})
		fmt.Fprintf(os.Stderr, "提示: 共 %d 个区域，只画结论最依赖规则的 %d 个（-figmax 可调整）\n", len(j.regions), len(idx))
	}
	var out []string
	for _, i := range idx {
		r := j.regions[i]
		f, err := j.computeFigure(ctx, r, threads)
		if err != nil {
			return nil, err
		}
		base := "figure"
		if len(j.regions) > 1 {
			name := r.Name
			if name == "" || strings.Contains(name, ":") {
				name = fmt.Sprintf("%s_%d-%d", f.chrom, r.Start+1, r.End)
			}
			base = fmt.Sprintf("figure_%03d_%s", i+1, safeName(name))
		}
		for _, ext := range j.fig.list() {
			lang := j.fig.lang
			if ext == "pdf" {
				lang = "en"
			}
			p := filepath.Join(dir, base+"."+ext)
			if err := os.WriteFile(p, j.renderFigure(f, f.caption(lang), ext), 0o644); err != nil {
				return nil, err
			}
			out = append(out, p)
		}
		p := filepath.Join(dir, base+".tsv")
		if err := j.writeFigTable(p, f); err != nil {
			return nil, err
		}
		out = append(out, p)
	}
	return out, nil
}
