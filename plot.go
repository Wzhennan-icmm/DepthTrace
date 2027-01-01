package main

// Command-line plotting: renders the same depth figure as the GUI to SVG or
// PDF without a browser (headless servers, batch figures for many regions or
// genes). The drawing code mirrors drawPlot() in web/index.html.

import (
	"bufio"
	"context"
	"fmt"
	"io"
	"math"
	"os"
	"slices"
	"sort"
	"strconv"
	"strings"
	"unicode/utf8"
)

// ---------------------------------------------------------------- options & data

type plotOpts struct {
	Files    []*BamFile
	Labels   []string
	Colors   []string
	Bin      int64 // 0 = auto
	Step     int64 // window step (bedtools makewindows -s); 0 = Bin
	Style    string
	Smooth   int
	Width    int
	TrackH   int
	Layout   string // stack | overlay
	YMode    string // robust | max | shared
	YMax     float64
	Log      bool
	Env      string // bin | base | none
	MeanLine bool
	Letters  bool // panel letters
	Theme    string
	Lang     string
	Filter   Filter
	Threads  int
	Annot    *Annotation
	Fasta    *Fasta
}

type plotRegion struct {
	Tid        int
	Start, End int64
	Name       string
	HL         string // gene ID to highlight
}

type plotTrack struct {
	name                  string
	color                 string
	mean, minM, maxM, cov []float64
	minD, maxD            []float64
	stats                 RegionStats
	err                   string
}

type plotData struct {
	chrom                        string
	start, end, bin, k, unit, fu int64
	step                         int64     // sliding windows: step (bin is the window size)
	ux                           []float64 // sliding windows: drawn range of unit i is ux[2i], ux[2i+1]
	n                            int
	tracks                       []*plotTrack
	gc                           []float64
	genes                        []int
}

func niceBinGo(v float64) int64 {
	if v <= 1 {
		return 1
	}
	p := math.Pow(10, math.Floor(math.Log10(v)))
	m := v / p
	switch {
	case m <= 1:
		m = 1
	case m <= 2:
		m = 2
	case m <= 2.5 && p >= 10:
		m = 2.5
	case m <= 5:
		m = 5
	default:
		m = 10
	}
	return int64(math.Round(m * p))
}

// setupSiteText opens the per-base text file of a figure: the depth of every
// base of the region, zeros included, one column per sample (same names as
// the figure legend). gz writes BGZF, which gzip/zcat read and tabix can
// index (-s1 -b2 -e2). The returned function closes the file.
func setupSiteText(o *plotOpts, pd *plotData, path string, gz bool, eo *ExportOpts) (closeFn func(ok bool) error, err error) {
	f, err := os.Create(path)
	if err != nil {
		return nil, err
	}
	var w io.Writer
	var bw *bufio.Writer
	var zw *bgzfWriter
	if gz {
		zw = newBGZFWriter(f, max(o.Threads, 1))
		w = zw
	} else {
		bw = bufio.NewWriterSize(f, 64<<10)
		w = bw
	}
	hdr := []byte("#Chr\tPos")
	for _, t := range pd.tracks {
		hdr = append(hdr, '\t')
		hdr = append(hdr, strings.Map(func(c rune) rune {
			if c == '\t' || c == '\n' || c == '\r' {
				return ' '
			}
			return c
		}, t.name)...)
	}
	hdr = append(hdr, '\n')
	if _, err = w.Write(hdr); err != nil {
		f.Close()
		os.Remove(path)
		return nil, err
	}
	eo.Site, eo.SiteOut = 2, w
	return func(ok bool) error {
		var err error
		if gz {
			err = zw.Close()
		} else {
			err = bw.Flush()
		}
		if cerr := f.Close(); err == nil {
			err = cerr
		}
		if err != nil || !ok {
			os.Remove(path)
		}
		return err
	}, nil
}

func windowCount(s, e, win, step int64) int64 {
	k0 := int64(0)
	if s >= win {
		k0 = (s-win)/step + 1
	}
	return (e-1)/step - k0 + 1
}

// writeWindowStats writes the coverage statistics of the windows -w/-step
// over the figure's region (bedtools makewindows -w/-s, windows start at
// multiples of the step on the chromosome and are clipped to the region).
// With a step other than the window size the figure is redrawn from these
// windows: each value is drawn over the central step-wide part of the full
// window (clipped to the region), so the drawn parts tile the region; edge
// windows whose central part lies outside the region are listed but not drawn.
func setupWindowStats(o *plotOpts, pd *plotData, r plotRegion, path string, gz bool, eo *ExportOpts) (finish func(ok bool) error, err error) {
	f, err := os.Create(path)
	if err != nil {
		return nil, err
	}
	fail := func(err error) (func(bool) error, error) {
		f.Close()
		os.Remove(path)
		return nil, err
	}
	var w io.Writer
	var bw *bufio.Writer
	var zw *bgzfWriter
	if gz {
		zw = newBGZFWriter(f, max(o.Threads, 1))
		w = zw
	} else {
		bw = bufio.NewWriterSize(f, 64<<10)
		w = bw
	}
	nf := len(o.Files)
	clean := func(s string) string {
		return strings.Map(func(c rune) rune {
			if c == '\t' || c == '\n' || c == '\r' {
				return ' '
			}
			return c
		}, s)
	}
	hdr := "#Chr\tStart\tEnd\tLength"
	if nf == 1 {
		hdr += "\tCoveredSite\tTotalDepth\tCoverage(%)\tMeanDepth"
	} else {
		for _, t := range pd.tracks {
			n := clean(t.name)
			hdr += "\t" + n + "_CoveredSite\t" + n + "_TotalDepth\t" + n + "_Coverage(%)\t" + n + "_MeanDepth"
		}
	}
	if o.Fasta != nil {
		hdr += "\tGC(%)"
	}
	if _, err = io.WriteString(w, hdr+"\n"); err != nil {
		return fail(err)
	}
	step := o.Step
	if step <= 0 {
		step = o.Bin
	}
	sliding := step != o.Bin
	// sliding windows are drawn K windows per unit, at most about 2 per pixel
	nwin := windowCount(r.Start, r.End, o.Bin, step)
	K := int64(1)
	if mp := int64(plotWidth(o.Width) * 2); nwin > mp {
		K = (nwin + mp - 1) / mp
	}
	nu := int((nwin + K - 1) / K)
	type unitAcc struct {
		n         int
		mean, cov float64
		mnM, mxM  float64
		mnD, mxD  uint32
	}
	var ua [][]unitAcc
	var ux []float64
	var gcs, ats []uint64
	if sliding {
		ua = make([][]unitAcc, nf)
		for k := range ua {
			ua[k] = make([]unitAcc, nu)
		}
		ux = make([]float64, 2*nu)
		gcs, ats = make([]uint64, nu), make([]uint64, nu)
	}
	chr := pd.chrom
	var line []byte
	var ord int64
	var used int
	var werr error
	eo.Bin, eo.Step, eo.GC = o.Bin, step, o.Fasta
	eo.WinFunc = func(sw *slideWin) {
		L := sw.End - sw.Start
		line = append(line[:0], chr...)
		line = append(line, '\t')
		line = strconv.AppendInt(line, sw.Start+1, 10)
		line = append(line, '\t')
		line = strconv.AppendInt(line, sw.End, 10)
		line = append(line, '\t')
		line = strconv.AppendInt(line, L, 10)
		for k := 0; k < nf; k++ {
			if pd.tracks[k].err != "" {
				line = append(line, "\tNA\tNA\tNA\tNA"...)
				continue
			}
			fw := sw.F[k]
			line = append(line, '\t')
			line = strconv.AppendUint(line, uint64(fw.Cov), 10)
			line = append(line, '\t')
			line = strconv.AppendUint(line, fw.Sum, 10)
			line = append(line, '\t')
			line = strconv.AppendFloat(line, pct(uint64(fw.Cov), L), 'f', 2, 64)
			line = append(line, '\t')
			line = strconv.AppendFloat(line, ratio(fw.Sum, L), 'f', 2, 64)
		}
		if o.Fasta != nil {
			line = append(line, '\t')
			if sw.ACGT > 0 {
				line = strconv.AppendFloat(line, 100*float64(sw.GC)/float64(sw.ACGT), 'f', 2, 64)
			} else {
				line = append(line, "NA"...)
			}
		}
		line = append(line, '\n')
		if _, err := w.Write(line); err != nil && werr == nil {
			werr = err
		}
		if !sliding {
			return
		}
		ws, W, S := float64(sw.Idx*step), float64(o.Bin), float64(step)
		a, b := ws, ws+W // step > window: the window itself
		if S <= W {
			a = ws + (W-S)/2
			b = a + S
		}
		a, b = math.Max(a, float64(r.Start)), math.Min(b, float64(r.End))
		if a >= b || ord >= nwin {
			return
		}
		u := int(ord / K)
		ord++
		used = u + 1
		if ua[0][u].n == 0 {
			ux[2*u] = a
		}
		ux[2*u+1] = b
		gcs[u] += uint64(sw.GC)
		ats[u] += uint64(sw.ACGT)
		for k := 0; k < nf; k++ {
			fw, q := sw.F[k], &ua[k][u]
			m := ratio(fw.Sum, L)
			if q.n == 0 {
				q.mnM, q.mxM, q.mnD, q.mxD = m, m, fw.Mn, fw.Mx
			}
			q.n++
			q.mean += m
			q.cov += pct(uint64(fw.Cov), L)
			q.mnM, q.mxM = math.Min(q.mnM, m), math.Max(q.mxM, m)
			q.mnD, q.mxD = min(q.mnD, fw.Mn), max(q.mxD, fw.Mx)
		}
	}
	return func(ok bool) (err error) {
		if werr != nil {
			err = werr
		} else if gz {
			err = zw.Close()
		} else {
			err = bw.Flush()
		}
		if cerr := f.Close(); err == nil {
			err = cerr
		}
		if err != nil || !ok {
			os.Remove(path)
			return err
		}
		if !sliding {
			return nil
		}
		// redraw the figure from the sliding windows
		nu = used
		pd.step, pd.k, pd.n, pd.ux = step, K, nu, ux[:2*nu]
		pd.unit = step * K
		for k, t := range pd.tracks {
			t.mean, t.cov, t.minD, t.maxD = make([]float64, nu), make([]float64, nu), make([]float64, nu), make([]float64, nu)
			t.minM, t.maxM = nil, nil
			if K > 1 {
				t.minM, t.maxM = make([]float64, nu), make([]float64, nu)
			}
			if t.err != "" {
				continue
			}
			for u := 0; u < nu; u++ {
				q := ua[k][u]
				if q.n == 0 {
					continue
				}
				t.mean[u], t.cov[u] = q.mean/float64(q.n), q.cov/float64(q.n)
				t.minD[u], t.maxD[u] = float64(q.mnD), float64(q.mxD)
				if K > 1 {
					t.minM[u], t.maxM[u] = q.mnM, q.mxM
				}
			}
		}
		if o.Fasta != nil {
			pd.gc = make([]float64, nu)
			for u := range pd.gc {
				pd.gc[u] = -1
				if ats[u] > 0 {
					pd.gc[u] = round2(100 * float64(gcs[u]) / float64(ats[u]))
				}
			}
		}
		return nil
	}, nil
}

// preparePlot sets up the figure geometry and one segment per file (nil
// where the file lacks the chromosome); Export fills the segments.
func preparePlot(o *plotOpts, r plotRegion) (*plotData, []*Segment) {
	f0 := o.Files[0]
	plotW := plotWidth(o.Width)
	bin := o.Bin
	if bin <= 0 {
		bin = niceBinGo(float64(r.End-r.Start) / plotW)
	}
	geo := NewSegment(r.Tid, r.Start, r.End, bin, int(plotW*2), false)
	pd := &plotData{chrom: f0.Refs[r.Tid].Name, start: r.Start, end: r.End, bin: bin, k: geo.K, unit: geo.Unit, fu: geo.FirstUnit, n: len(geo.Units)}
	pal := plotPalette[o.Theme]
	segs := make([]*Segment, len(o.Files))
	for fi, bf := range o.Files {
		t := &plotTrack{name: displayName(bf)}
		if fi < len(o.Labels) && o.Labels[fi] != "" {
			t.name = o.Labels[fi]
		}
		switch {
		case fi < len(o.Colors) && o.Colors[fi] != "":
			t.color = o.Colors[fi]
		case fi < len(pal):
			t.color = pal[fi]
		default:
			t.color = plotThemes[o.Theme].extra
		}
		n := pd.n
		t.mean, t.cov, t.minD, t.maxD = make([]float64, n), make([]float64, n), make([]float64, n), make([]float64, n)
		if pd.k > 1 {
			t.minM, t.maxM = make([]float64, n), make([]float64, n)
		}
		pd.tracks = append(pd.tracks, t)
		tid, ok := bf.RefID(pd.chrom)
		if !ok {
			t.err = "no " + pd.chrom
			continue
		}
		end := min(r.End, bf.Refs[tid].Len)
		if end <= r.Start {
			continue
		}
		segs[fi] = newSegmentK(tid, r.Start, end, bin, pd.k)
	}
	return pd, segs
}

// finishPlot turns the filled segments into the drawn arrays and statistics.
func finishPlot(o *plotOpts, pd *plotData, segs []*Segment) {
	for fi, t := range pd.tracks {
		sg := segs[fi]
		if sg == nil {
			continue
		}
		for i := range sg.Units {
			if i >= pd.n {
				break
			}
			u := &sg.Units[i]
			if u.len == 0 {
				continue
			}
			t.mean[i] = float64(u.sum) / float64(u.len)
			t.cov[i] = 100 * float64(u.cov) / float64(u.len)
			t.minD[i], t.maxD[i] = float64(u.minD), float64(u.maxD)
			if t.minM != nil {
				t.minM[i], t.maxM[i] = float64(u.minM), float64(u.maxM)
			}
		}
		t.stats = StatsFromSegments([]*Segment{sg})
	}
	if o.Fasta != nil {
		pd.gc = gcUnits(o.Fasta, segOut{Chrom: pd.chrom, Start: pd.start, End: pd.end, Bin: pd.bin, K: pd.k, Unit: pd.unit, FirstUnit: pd.fu, N: pd.n})
	}
	if o.Annot != nil {
		pd.genes = o.Annot.GenesIn(pd.chrom, pd.start, pd.end)
	}
}

// figureFiles are the optional text files written with a figure.
type figureFiles struct {
	site, win     string
	siteGz, winGz bool
}

// computeFigure decodes the region once and fills the figure, its per-base
// text and its window statistics in the same pass.
func computeFigure(ctx context.Context, o *plotOpts, r plotRegion, ff figureFiles) (*plotData, error) {
	pd, segs := preparePlot(o, r)
	eo := &ExportOpts{Files: o.Files, Regions: []Region{{Tid: r.Tid, Start: r.Start, End: r.End}}, Filter: o.Filter,
		Threads: max(o.Threads, 1), Segs: segs, Align: pd.bin}
	var closers []func(bool) error
	var winFinish func(bool) error
	done := func(ok bool) error {
		var err error
		for _, c := range closers {
			if e := c(ok); err == nil {
				err = e
			}
		}
		return err
	}
	if ff.site != "" {
		c, err := setupSiteText(o, pd, ff.site, ff.siteGz, eo)
		if err != nil {
			return nil, err
		}
		closers = append(closers, c)
	}
	if ff.win != "" && o.Bin > 0 {
		c, err := setupWindowStats(o, pd, r, ff.win, ff.winGz, eo)
		if err != nil {
			done(false)
			return nil, err
		}
		winFinish = c
	}
	if err := Export(ctx, eo); err != nil {
		done(false)
		if winFinish != nil {
			winFinish(false)
		}
		return nil, err
	}
	finishPlot(o, pd, segs)
	err := done(true)
	if winFinish != nil { // after finishPlot: sliding windows redraw the tracks
		if e := winFinish(err == nil); err == nil {
			err = e
		}
	}
	return pd, err
}

// ---------------------------------------------------------------- formatting

func fmtIntG(v float64) string {
	s := strconv.FormatInt(int64(math.Round(v)), 10)
	neg := strings.HasPrefix(s, "-")
	s = strings.TrimPrefix(s, "-")
	var out []byte
	for i := range s {
		if i > 0 && (len(s)-i)%3 == 0 {
			out = append(out, ',')
		}
		out = append(out, s[i])
	}
	if neg {
		return "-" + string(out)
	}
	return string(out)
}

func trimZeros(s string) string {
	if strings.Contains(s, ".") {
		s = strings.TrimRight(strings.TrimRight(s, "0"), ".")
	}
	return s
}

func fmtBpG(v float64) string {
	v = math.Abs(v)
	switch {
	case v >= 1e9:
		return trimZeros(strconv.FormatFloat(v/1e9, 'f', 2, 64)) + " Gb"
	case v >= 1e6:
		return trimZeros(strconv.FormatFloat(v/1e6, 'f', 2, 64)) + " Mb"
	case v >= 1e3:
		return trimZeros(strconv.FormatFloat(v/1e3, 'f', 2, 64)) + " kb"
	}
	return strconv.Itoa(int(math.Round(v))) + " bp"
}

func fmtDepthG(v float64) string {
	switch {
	case math.IsNaN(v):
		return "-"
	case v >= 1000:
		return fmtIntG(v)
	case v >= 100:
		return strconv.FormatFloat(v, 'f', 0, 64)
	case v >= 10:
		return strconv.FormatFloat(v, 'f', 1, 64)
	}
	return strconv.FormatFloat(v, 'f', 2, 64)
}

func fmtCompactG(v float64) string {
	a := math.Abs(v)
	switch {
	case a >= 1e6:
		return trimZeros(strconv.FormatFloat(v/1e6, 'f', 1, 64)) + "M"
	case a >= 1e4:
		return strconv.FormatFloat(v/1e3, 'f', 0, 64) + "K"
	case a >= 1000:
		return fmtIntG(v)
	case a < 10 && v != math.Trunc(v):
		return trimZeros(strconv.FormatFloat(v, 'f', 1, 64))
	}
	return strconv.FormatFloat(v, 'f', 0, 64)
}

func niceStepG(raw float64) float64 {
	if !(raw > 0) {
		return 1
	}
	p := math.Pow(10, math.Floor(math.Log10(raw)))
	m := raw / p
	switch {
	case m <= 1:
		m = 1
	case m <= 2:
		m = 2
	case m <= 5:
		m = 5
	default:
		m = 10
	}
	return m * p
}

// ---------------------------------------------------------------- rendering

type plotLabels struct {
	mean, median, cov, gc, yTop string
}

var plotText = map[string]plotLabels{
	"zh": {"均值", "中位数", "覆盖度", "GC 含量 (%)", "Y 上限 %s（部分高峰超出）"},
	"en": {"mean", "median", "coverage", "GC content (%)", "y max %s (some peaks clipped)"},
}

func (o *plotOpts) yLimit(tracks []*plotTrack) float64 {
	if o.YMax > 0 {
		return o.YMax
	}
	var vals []float64
	mx := 0.0
	for _, t := range tracks {
		for i, v := range t.mean {
			vals = append(vals, v)
			hi := v
			if o.Env == "base" {
				hi = t.maxD[i]
			} else if o.Env == "bin" && t.maxM != nil {
				hi = t.maxM[i]
			}
			mx = math.Max(mx, hi)
		}
	}
	if len(vals) == 0 {
		return 1
	}
	if o.YMode == "max" {
		if mx <= 0 {
			return 1 // all-zero region (e.g. strict filters): keep a readable 0–1 axis
		}
		return mx
	}
	sort.Float64s(vals)
	p := vals[min(len(vals)-1, int(float64(len(vals))*0.995))]
	top := vals[len(vals)-1]
	robust := p * 1.25
	if top <= p*1.25 {
		robust = top * 1.04
	}
	if robust <= 0 {
		return 1
	}
	return robust
}

func (o *plotOpts) yTicks(ymax float64) ([]float64, float64) {
	if o.Log {
		t := []float64{0}
		for v := 1.0; v <= ymax*1.0001; v *= 10 {
			t = append(t, v)
			if ymax < 300 && 3*v <= ymax { // few decades
				t = append(t, 3*v)
			}
		}
		return t, ymax
	}
	raw := ymax / 4
	p := math.Pow(10, math.Floor(math.Log10(raw)))
	m := raw / p
	switch {
	case m <= 1:
		m = 1
	case m <= 2:
		m = 2
	case m <= 2.5:
		m = 2.5
	case m <= 5:
		m = 5
	default:
		m = 10
	}
	step := m * p
	top := math.Ceil(ymax/step-1e-9) * step
	var ticks []float64
	for v := 0.0; v <= top+step*1e-6; v += step {
		ticks = append(ticks, math.Round(v*1e9)/1e9)
	}
	return ticks, top
}

func smoothG(arr []float64, k int) []float64 {
	h, n := k>>1, len(arr)
	ps := make([]float64, n+1)
	for i, v := range arr {
		ps[i+1] = ps[i] + v
	}
	out := make([]float64, n)
	for i := range arr {
		a, b := max(0, i-h), min(n, i+h+1)
		out[i] = (ps[b] - ps[a]) / float64(b-a)
	}
	return out
}

// renderPlot draws one region, as SVG or PDF. name is a gene or the name of
// a region; caption is the text below the figure.
func renderPlot(o *plotOpts, pd *plotData, name, caption, hlGene, format string) []byte {
	p := newPage(format, o.Theme, o.Lang, float64(o.Width))
	p.letters = o.Letters
	p.view(pd.chrom, pd.start, pd.end)
	cv, th, tx := p.cv, p.th, plotText[p.lang]
	X0, X1 := p.X0, p.X1
	unitRange := func(i int) (float64, float64) {
		if pd.ux != nil {
			return p.px(pd.ux[2*i]), p.px(pd.ux[2*i+1])
		}
		a := (pd.fu + int64(i)) * pd.unit
		return p.px(float64(max(a, pd.start))), p.px(float64(min(a+pd.unit, pd.end)))
	}
	pxPerUnit := (X1 - X0) / (float64(pd.end-pd.start) / float64(pd.unit))
	overlay := o.Layout == "overlay"
	style := o.Style
	if style == "" || style == "auto" {
		style = "area"
		if pxPerUnit >= 5 {
			style = "bar"
		}
	}
	if overlay && (style == "bar" || style == "heat") {
		style = "step"
	}
	heat := style == "heat"
	lineW := lwCurve
	if pxPerUnit >= 3 || overlay {
		lineW = 1.4
	}
	ptR := math.Max(1.6, math.Min(4, pxPerUnit*0.35))
	markAlpha := 1.0
	if style == "point" {
		markAlpha = 0.7
		if pd.n > 3000 {
			markAlpha = 0.4
		}
	}
	if o.Smooth > 1 {
		markAlpha *= 0.45
	}

	groups := [][]*plotTrack{pd.tracks}
	if !overlay {
		groups = nil
		for _, t := range pd.tracks {
			groups = append(groups, []*plotTrack{t})
		}
	}
	h := float64(o.TrackH)
	if h <= 0 {
		switch {
		case heat:
			h = 26
		case len(groups) > 3:
			h = 96
		default:
			h = 140
		}
	}
	shared := 0.0
	if o.YMode == "shared" || overlay || heat {
		shared = o.yLimit(pd.tracks)
	}
	p.title(name)
	for gi, grp := range groups {
		ymaxRaw := shared
		if ymaxRaw == 0 {
			ymaxRaw = o.yLimit(grp)
		}
		ticks, top := o.yTicks(ymaxRaw)
		hy := p.head()
		y0 := p.y
		base := y0 + h
		frac := func(v float64) float64 {
			if o.Log {
				return math.Log10(1+math.Max(0, v)) / math.Log10(1+top)
			}
			return v / top
		}
		Y := func(v float64) float64 { return base - math.Max(0, math.Min(1, frac(v)))*h }
		id := "depth"
		if len(groups) > 1 {
			id = fmt.Sprintf("depth-%d", gi+1)
		}
		label := grp[0].name
		if len(grp) > 1 {
			label = "depth"
		}
		p.panel(id, label, y0, h, 0, top)
		// the line above: names and statistics
		hx := X0
		for _, t := range grp {
			switch {
			case heat:
			case style == "point" || style == "pointline":
				cv.circles([][2]float64{{hx + 4.5, hy}}, 3.5, t.color, 1)
				hx += 14
			case overlay:
				cv.path([]pathOp{{'M', hx, hy}, {'L', hx + 13, hy}}, "", 0, t.color, 1, 2)
				hx += 18
			default:
				cv.round(hx, hy-4.5, 9, 9, 2, t.color, 1)
				hx += 14
			}
			cv.text(hx, hy, t.name, fzHead, fBold, th.ink, 'l', 'm')
			hx += textWidth(t.name, fzHead, fBold) + 8
			st := t.stats
			sum := fmt.Sprintf("%s %s× · %s %s× · %s %.2f%%", tx.mean, fmtDepthG(st.Mean), tx.median, fmtDepthG(st.Median), tx.cov, st.Coverage)
			if t.err != "" {
				sum = "(" + t.err + ")"
			}
			cv.text(hx, hy, sum, fzText, fRegular, th.ink2, 'l', 'm')
			hx += textWidth(sum, fzText, fRegular) + 22
		}
		if !heat {
			axis := p.tr("深度 (×)", "Depth (×)")
			if o.Log {
				axis = p.tr("深度 (×，对数)", "Depth (×, log)")
			}
			p.scale(y0, h, ticks, Y, fmtCompactG, axis)
		} else if gi == 0 { // the scale of the colours is the same for all samples
			topS := fmtCompactG(top) + "×"
			lx := X1 - 110
			cv.text(lx-5, hy, "0", fzTick, fRegular, th.ink2, 'r', 'm')
			p.ramp(lx, hy, 110, th.heat)
			cv.text(X1+5, hy, topS, fzTick, fRegular, th.ink2, 'l', 'm')
		}
		if !heat && !overlay && !o.Log && slices.Max(append(grp[0].mean, 0)) > top {
			s := fmt.Sprintf(tx.yTop, fmtCompactG(top))
			if hx+textWidth(s, fzNote, fRegular) < p.W-8 {
				cv.text(p.W-8, hy, s, fzNote, fRegular, th.ink2, 'r', 'm')
			}
		}
		if o.MeanLine && !overlay && !heat && grp[0].stats.Mean > 0 {
			t := grp[0]
			if m := t.stats.Mean; m <= top {
				p.refLine(Y(m), tx.mean, fmtDepthG(m)+"×")
			}
		}
		cv.clip(X0, y0-1, X1-X0, h+2)
		for _, t := range grp {
			if pd.n == 0 {
				continue
			}
			col := t.color
			if heat {
				drawStrip(cv, th, pd.n, unitRange, y0, h, func(i int) float64 { return frac(t.mean[i]) })
				continue
			}
			o.drawTrack(p, pd, t, style, overlay, unitRange, Y, base, lineW, ptR, markAlpha)
			if o.Smooth > 1 {
				var pl []pathOp
				for i, v := range smoothG(t.mean, o.Smooth) {
					a, b := unitRange(i)
					op := byte('L')
					if i == 0 {
						op = 'M'
					}
					pl = append(pl, pathOp{op, (a + b) / 2, Y(v)})
				}
				if !overlay {
					cv.path(pl, "", 0, th.surface, 0.9, 4.5)
				}
				cv.path(pl, "", 0, col, 1, 2)
			}
		}
		cv.unclip()
		cv.close()
		p.y += h + pGap
		if heat {
			p.y -= 6
		}
	}
	if heat {
		p.y += 6
	}
	if pd.gc != nil {
		p.gcPanel(pd, unitRange, tx.gc)
	}
	if o.Annot != nil {
		p.genes(o.Annot, pd.genes, hlGene)
	}
	p.xAxis()
	p.caption(caption)
	return p.finish()
}

// drawTrack draws the depth of one sample.
func (o *plotOpts) drawTrack(p *page, pd *plotData, t *plotTrack, style string, overlay bool, unitRange func(int) (float64, float64), Y func(float64) float64, base, lineW, ptR, alpha float64) {
	cv, th, col := p.cv, p.th, t.color
	var envLo, envHi []float64
	if o.Env == "base" {
		envLo, envHi = t.minD, t.maxD
	} else if o.Env == "bin" && t.minM != nil {
		envLo, envHi = t.minM, t.maxM
	}
	step := func(arr []float64, rev bool) []pathOp {
		out := make([]pathOp, 0, 2*pd.n)
		for k := 0; k < pd.n; k++ {
			i := k
			if rev {
				i = pd.n - 1 - k
			}
			a, b := unitRange(i)
			if rev {
				a, b = b, a
			}
			y := Y(arr[i])
			out = append(out, pathOp{'L', a, y}, pathOp{'L', b, y})
		}
		return out
	}
	if envHi != nil && style != "bar" {
		q := step(envHi, false)
		q[0].op = 'M'
		q = append(append(q, step(envLo, true)...), pathOp{op: 'Z'})
		a := 0.22
		if overlay {
			a = 0.12
		}
		cv.path(q, col, a, "", 0, 0)
	}
	switch style {
	case "bar":
		if a, b := unitRange(0); b-a < 4 { // too narrow for gaps: one shape
			line := step(t.mean, false)
			_, end := unitRange(pd.n - 1)
			q := append(append([]pathOp{{'M', a, base}}, line...), pathOp{'L', end, base}, pathOp{op: 'Z'})
			cv.path(q, col, 0.85*alpha, "", 0, 0)
			break
		}
		for i := 0; i < pd.n; i++ {
			xa, xb := unitRange(i)
			w := xb - xa
			gap := 0.0
			if w >= 10 {
				gap = 2
			} else if w >= 4 {
				gap = 1
			}
			if y := Y(t.mean[i]); base-y > 0.2 {
				// round at the top only: the lower half of the corners is below the base line
				r := math.Min(2.5, math.Min((w-gap)/3, base-y))
				cv.round(xa+gap/2, y, w-gap, base-y+r, r, col, 0.9*alpha)
			}
		}
	case "area", "step":
		line := step(t.mean, false)
		if style == "area" {
			a, _ := unitRange(0)
			_, b := unitRange(pd.n - 1)
			q := append([]pathOp{{'M', a, base}}, line...)
			q = append(q, pathOp{'L', b, base}, pathOp{op: 'Z'})
			fa := 0.2
			if overlay {
				fa = 0.07
			}
			cv.path(q, col, fa*alpha, "", 0, 0)
		}
		line[0].op = 'M'
		cv.path(line, "", 0, col, alpha, lineW)
	default: // line, point, pointline
		var pl []pathOp
		var pts [][2]float64
		for i := 0; i < pd.n; i++ {
			a, b := unitRange(i)
			x, y := (a+b)/2, Y(t.mean[i])
			op := byte('L')
			if i == 0 {
				op = 'M'
			}
			pl = append(pl, pathOp{op, x, y})
			pts = append(pts, [2]float64{x, y})
		}
		switch style {
		case "line":
			cv.path(pl, "", 0, col, alpha, lineW)
		case "pointline":
			cv.path(pl, "", 0, col, alpha*0.5, 1)
		}
		if style != "line" {
			if style == "pointline" && ptR >= 2 && pd.n < 400 {
				cv.circles(pts, ptR+1.5, th.surface, 1)
			}
			cv.circles(pts, ptR, col, alpha)
		}
	}
}

// drawStrip draws values from 0 to 1 as colours; neighbours of one colour
// are joined.
func drawStrip(cv canvas, th plotTheme, n int, unitRange func(int) (float64, float64), y0, h float64, f func(int) float64) {
	from, to, col := -1.0, 0.0, ""
	flush := func() {
		if from >= 0 {
			cv.rect(from, y0, math.Max(to-from+0.3, 0.75), h, col, 1) // no seams
		}
	}
	for i := 0; i < n; i++ {
		a, b := unitRange(i)
		c := heatColorG(th.heat, math.Round(math.Max(0, math.Min(1, f(i)))*96)/96)
		if c == col && math.Abs(a-to) < 0.01 {
			to = b
			continue
		}
		flush()
		from, to, col = a, b, c
	}
	flush()
}

// gcPanel draws the GC content, with a line at 50 %.
func (p *page) gcPanel(pd *plotData, unitRange func(int) (float64, float64), name string) {
	const h = 52.0
	hy := p.head()
	y0 := p.y
	Y := func(v float64) float64 { return y0 + h - math.Max(0, math.Min(1, v/100))*h }
	p.panel("gc", name, y0, h, 0, 100)
	sum, n := 0.0, 0
	for _, v := range pd.gc {
		if v >= 0 {
			sum += v
			n++
		}
	}
	note := ""
	if n > 0 {
		note = fmt.Sprintf("%s %.1f%%", plotText[p.lang].mean, sum/float64(n))
	}
	p.headText(p.X0, hy, name, note)
	p.scale(y0, h, []float64{0, 50, 100}, Y, fmtCompactG, "")
	p.cv.clip(p.X0, y0-1, p.X1-p.X0, h+2)
	var line []pathOp
	pen := false
	for i := 0; i < pd.n; i++ {
		if pd.gc[i] < 0 {
			pen = false
			continue
		}
		a, b := unitRange(i)
		op := byte('L')
		if !pen {
			op, pen = 'M', true
		}
		line = append(line, pathOp{op, a, Y(pd.gc[i])}, pathOp{'L', b, Y(pd.gc[i])})
	}
	p.cv.path(line, "", 0, p.th.ink2, 0.9, 1)
	p.cv.unclip()
	p.cv.close()
	p.y += h + pGap
}

// plotCaption says how the numbers of a figure were made.
func plotCaption(o *plotOpts, pd *plotData, lang string) string {
	f := o.Filter
	bin := "bin " + fmtBpG(float64(pd.bin))
	if pd.step > 0 {
		bin = fmt.Sprintf("窗口 %s · 步长 %s", fmtBpG(float64(pd.bin)), fmtBpG(float64(pd.step)))
		if lang == "en" {
			bin = fmt.Sprintf("window %s · step %s", fmtBpG(float64(pd.bin)), fmtBpG(float64(pd.step)))
		}
	}
	if lang == "en" {
		s := fmt.Sprintf("%s · MAPQ≥%d · exclude FLAG %d", bin, f.MinMapQ, f.Excl)
		if f.CountDel {
			s += " · deletions counted"
		}
		if f.OverlapFirst {
			s += " · mate overlap: first mate only"
		} else if f.NoOverlap {
			s += " · mate overlap counted once"
		}
		return s + qualDesc(f, "en") + " · " + appName + " " + version
	}
	s := fmt.Sprintf("%s · MAPQ≥%d · 排除 FLAG %d", bin, f.MinMapQ, f.Excl)
	if f.CountDel {
		s += " · 计入缺失"
	}
	if f.OverlapFirst {
		s += " · 配对重叠只计先到的一端"
	} else if f.NoOverlap {
		s += " · 去除配对重叠"
	}
	return s + qualDesc(f, "zh") + " · " + appName + " " + version
}

// qualDesc describes the alignment-quality filters for figure captions.
func qualDesc(f Filter, lang string) string {
	var b strings.Builder
	add := func(zh, en string) {
		b.WriteString(" · ")
		if lang == "en" {
			b.WriteString(en)
		} else {
			b.WriteString(zh)
		}
	}
	if f.Unique {
		add("唯一比对", "unique reads")
	}
	if f.Primary {
		add("最优比对", "primary alignments")
	}
	if f.MinIdent > 0 {
		pct := strconv.FormatFloat(math.Round(f.MinIdent*10000)/100, 'f', -1, 64) + "%"
		add("一致度≥"+pct, "identity≥"+pct)
	}
	if f.MinLen > 0 {
		l := fmtBpG(float64(f.MinLen))
		add("比对长度≥"+l, "aligned length≥"+l)
	}
	if f.MinBaseQ > 0 {
		q := strconv.Itoa(f.MinBaseQ)
		add("碱基质量≥"+q, "base quality≥"+q)
	}
	return b.String()
}

func safeName(s string) string {
	var b strings.Builder
	for _, r := range s {
		switch {
		case r == ':' || r == '/' || r == '\\' || r == ' ' || r == '*' || r == '?' || r == '"' || r == '<' || r == '>' || r == '|' || r == ';' || r == '=' || r == ',':
			b.WriteByte('_')
		default:
			b.WriteRune(r)
		}
	}
	out := b.String()
	if utf8.RuneCountInString(out) > 80 {
		out = string([]rune(out)[:80])
	}
	return out
}

// isTx reports whether q is a transcript ID of gene gi.
func (o *plotOpts) isTx(q string, gi int) bool {
	for _, ti := range o.Annot.Genes[gi].Tx {
		if strings.EqualFold(o.Annot.Tx[ti].ID, q) {
			return true
		}
	}
	return false
}
