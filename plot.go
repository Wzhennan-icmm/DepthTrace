package main

// Command-line plotting: renders the same depth figure as the GUI to SVG or
// PDF without a browser (headless servers, batch figures for many regions or
// genes). The drawing code mirrors drawPlot() in web/index.html.

import (
	"bufio"
	"bytes"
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

var plotPalette = map[string][]string{
	"light": {"#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"},
	"dark":  {"#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef", "#eb6263"},
}

type plotTheme struct {
	surface, ink, ink2, grid, axis, accent, band, extra string
	heat                                                []string
}

var plotThemes = map[string]plotTheme{
	"light": {"#ffffff", "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#257de0", "#f9f9f9", "#8a8a8a",
		[]string{"#f3f8fe", "#c6ddf8", "#86b6ef", "#3f87de", "#1d58ad", "#0b2c60"}},
	"dark": {"#191919", "#efefef", "#9c9c9c", "#303030", "#474747", "#338ced", "#1e1e1e", "#7a7a7a",
		[]string{"#1c232c", "#1e3b60", "#2861a6", "#4a8fe1", "#8fc0f4", "#e0eefd"}},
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

const (
	pmLeft, pmRight, pmTop, pmBottom, pmHead, pmGap = 62.0, 18.0, 6.0, 30.0, 22.0, 10.0
	pRowH                                           = 26.0
	pMaxRows                                        = 10
)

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
	if mp := int64((float64(o.Width) - pmLeft - pmRight) * 2); nwin > mp {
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
	plotW := float64(o.Width) - pmLeft - pmRight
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

// ---------------------------------------------------------------- canvas backends

type pathOp struct {
	op   byte // M L Z
	x, y float64
}

type canvas interface {
	rect(x, y, w, h float64, color string, alpha float64)
	path(p []pathOp, fill string, fillAlpha float64, stroke string, strokeAlpha, width float64)
	circles(pts [][2]float64, r float64, color string, alpha float64)
	text(x, y float64, s string, size float64, bold bool, color string, anchor, base byte)
	clip(x, y, w, h float64)
	unclip()
	finish() []byte
}

// appendF2 appends v rounded to two decimals, without trailing zeros.
func appendF2(b []byte, v float64) []byte {
	x := math.Round(v * 100)
	if x == 0 || !(math.Abs(x) < 1e15) { // also -0 and NaN
		return strconv.AppendFloat(b, x/100, 'f', -1, 64)
	}
	if x < 0 {
		b = append(b, '-')
		x = -x
	}
	n := uint64(x)
	b = appendDec(b, n/100)
	if r := n % 100; r != 0 {
		b = append(b, '.', byte('0'+r/10))
		if r %= 10; r != 0 {
			b = append(b, byte('0'+r))
		}
	}
	return b
}

func f2(v float64) string { return string(appendF2(make([]byte, 0, 32), v)) }

func xmlEsc(s string) string {
	r := strings.NewReplacer("&", "&amp;", "<", "&lt;", ">", "&gt;", `"`, "&quot;")
	return r.Replace(s)
}

const svgFont = `system-ui, -apple-system, 'Segoe UI', 'PingFang SC', 'Microsoft YaHei', 'Noto Sans CJK SC', 'Helvetica Neue', Arial, sans-serif`

type svgCanvas struct {
	w, h  float64
	b     bytes.Buffer
	defs  bytes.Buffer
	clips int
}

func newSVG(w, h float64) *svgCanvas { return &svgCanvas{w: w, h: h} }

func (c *svgCanvas) rect(x, y, w, h float64, color string, alpha float64) {
	fmt.Fprintf(&c.b, `<rect x="%s" y="%s" width="%s" height="%s" fill="%s"%s/>`+"\n", f2(x), f2(y), f2(w), f2(h), color, opacity("fill-opacity", alpha))
}

func opacity(attr string, a float64) string {
	if a >= 1 {
		return ""
	}
	return fmt.Sprintf(` %s="%s"`, attr, f2(a))
}

func svgPathD(b []byte, p []pathOp) []byte {
	b = slices.Grow(b, 14*len(p))
	for _, o := range p {
		switch o.op {
		case 'M', 'L':
			b = append(b, o.op)
			b = appendF2(b, o.x)
			b = append(b, ' ')
			b = appendF2(b, o.y)
		case 'Z':
			b = append(b, 'Z')
		}
	}
	return b
}

func (c *svgCanvas) path(p []pathOp, fill string, fa float64, stroke string, sa, width float64) {
	if len(p) == 0 {
		return
	}
	f := "none"
	if fill != "" {
		f = fill
	}
	s := ""
	if stroke != "" {
		s = fmt.Sprintf(` stroke="%s" stroke-width="%s" stroke-linejoin="round" stroke-linecap="round"%s`, stroke, f2(width), opacity("stroke-opacity", sa))
	}
	fo := ""
	if fill != "" {
		fo = opacity("fill-opacity", fa)
	}
	c.b.WriteString(`<path d="`)
	c.b.Write(svgPathD(c.b.AvailableBuffer(), p))
	fmt.Fprintf(&c.b, `" fill="%s"%s%s/>`+"\n", f, fo, s)
}

func (c *svgCanvas) circles(pts [][2]float64, r float64, color string, alpha float64) {
	if len(pts) == 0 {
		return
	}
	c.b.WriteString(`<path d="`)
	arcs := fmt.Sprintf("a%s %s 0 1 0 %s 0a%s %s 0 1 0 %s 0", f2(r), f2(r), f2(2*r), f2(r), f2(r), f2(-2*r))
	b := slices.Grow(c.b.AvailableBuffer(), len(pts)*(16+len(arcs)))
	for _, q := range pts {
		b = append(b, 'M')
		b = appendF2(b, q[0]-r)
		b = append(b, ' ')
		b = appendF2(b, q[1])
		b = append(b, arcs...)
	}
	c.b.Write(b)
	fmt.Fprintf(&c.b, `" fill="%s"%s/>`+"\n", color, opacity("fill-opacity", alpha))
}

func (c *svgCanvas) text(x, y float64, s string, size float64, bold bool, color string, anchor, base byte) {
	a := map[byte]string{'l': "start", 'c': "middle", 'r': "end"}[anchor]
	dy := map[byte]string{'m': "0.35em", 't': "0.8em", 'b': "0"}[base]
	w := ""
	if bold {
		w = ` font-weight="600"`
	}
	fmt.Fprintf(&c.b, `<text x="%s" y="%s" dy="%s" text-anchor="%s" font-size="%s"%s fill="%s">%s</text>`+"\n", f2(x), f2(y), dy, a, f2(size), w, color, xmlEsc(s))
}

func (c *svgCanvas) clip(x, y, w, h float64) {
	c.clips++
	fmt.Fprintf(&c.defs, `<clipPath id="c%d"><rect x="%s" y="%s" width="%s" height="%s"/></clipPath>`, c.clips, f2(x), f2(y), f2(w), f2(h))
	fmt.Fprintf(&c.b, `<g clip-path="url(#c%d)">`+"\n", c.clips)
}

func (c *svgCanvas) unclip() { c.b.WriteString("</g>\n") }

func (c *svgCanvas) finish() []byte {
	var out bytes.Buffer
	fmt.Fprintf(&out, `<svg xmlns="http://www.w3.org/2000/svg" width="%s" height="%s" viewBox="0 0 %s %s" font-family="%s">`+"\n", f2(c.w), f2(c.h), f2(c.w), f2(c.h), xmlEsc(svgFont))
	fmt.Fprintf(&out, "<defs>%s</defs>\n", c.defs.String())
	out.Write(c.b.Bytes())
	out.WriteString("</svg>\n")
	return out.Bytes()
}

// pdfCanvas writes a single-page PDF with the standard Helvetica fonts.
// Coordinates are y-down like SVG; the page is flipped once with cm.
type pdfCanvas struct {
	w, h   float64
	b      bytes.Buffer
	alphas map[string]string
}

func (c *pdfCanvas) point(o pathOp, end string) {
	b := append(appendF2(c.b.AvailableBuffer(), o.x), ' ')
	c.b.Write(append(appendF2(b, o.y), end...))
}

func newPDF(w, h float64) *pdfCanvas {
	c := &pdfCanvas{w: w, h: h, alphas: map[string]string{}}
	fmt.Fprintf(&c.b, "1 0 0 -1 0 %s cm\n1 j 1 J\n", f2(h))
	return c
}

func parseColor(s string) (r, g, b float64) {
	if strings.HasPrefix(s, "#") && len(s) == 7 {
		v, _ := strconv.ParseUint(s[1:], 16, 32)
		return float64(v>>16&255) / 255, float64(v>>8&255) / 255, float64(v&255) / 255
	}
	if strings.HasPrefix(s, "rgb(") {
		p := strings.Split(strings.TrimSuffix(strings.TrimPrefix(s, "rgb("), ")"), ",")
		if len(p) == 3 {
			x, _ := strconv.Atoi(strings.TrimSpace(p[0]))
			y, _ := strconv.Atoi(strings.TrimSpace(p[1]))
			z, _ := strconv.Atoi(strings.TrimSpace(p[2]))
			return float64(x) / 255, float64(y) / 255, float64(z) / 255
		}
	}
	return 0, 0, 0
}

func (c *pdfCanvas) gs(fa, sa float64) string {
	k := f2(fa) + "/" + f2(sa)
	name, ok := c.alphas[k]
	if !ok {
		name = fmt.Sprintf("GS%d", len(c.alphas)+1)
		c.alphas[k] = name
	}
	return "/" + name + " gs\n"
}

func (c *pdfCanvas) color(s string, stroke bool) string {
	r, g, b := parseColor(s)
	op := "rg"
	if stroke {
		op = "RG"
	}
	return fmt.Sprintf("%s %s %s %s\n", f2(r), f2(g), f2(b), op)
}

func (c *pdfCanvas) rect(x, y, w, h float64, color string, alpha float64) {
	c.b.WriteString("q\n" + c.gs(alpha, 1) + c.color(color, false))
	fmt.Fprintf(&c.b, "%s %s %s %s re f\nQ\n", f2(x), f2(y), f2(w), f2(h))
}

func (c *pdfCanvas) pathOps(p []pathOp) {
	for _, o := range p {
		switch o.op {
		case 'M':
			c.point(o, " m\n")
		case 'L':
			c.point(o, " l\n")
		case 'Z':
			c.b.WriteString("h\n")
		}
	}
}

func (c *pdfCanvas) path(p []pathOp, fill string, fa float64, stroke string, sa, width float64) {
	if len(p) == 0 {
		return
	}
	if fill != "" {
		c.b.WriteString("q\n" + c.gs(fa, 1) + c.color(fill, false))
		c.pathOps(p)
		c.b.WriteString("f\nQ\n")
	}
	if stroke != "" {
		c.b.WriteString("q\n" + c.gs(1, sa) + c.color(stroke, true))
		fmt.Fprintf(&c.b, "%s w\n", f2(width))
		c.pathOps(p)
		c.b.WriteString("S\nQ\n")
	}
}

func (c *pdfCanvas) circles(pts [][2]float64, r float64, color string, alpha float64) {
	if len(pts) == 0 {
		return
	}
	k := 0.5523 * r
	c.b.WriteString("q\n" + c.gs(alpha, 1) + c.color(color, false))
	for _, q := range pts {
		x, y := q[0], q[1]
		fmt.Fprintf(&c.b, "%s %s m\n", f2(x+r), f2(y))
		fmt.Fprintf(&c.b, "%s %s %s %s %s %s c\n", f2(x+r), f2(y+k), f2(x+k), f2(y+r), f2(x), f2(y+r))
		fmt.Fprintf(&c.b, "%s %s %s %s %s %s c\n", f2(x-k), f2(y+r), f2(x-r), f2(y+k), f2(x-r), f2(y))
		fmt.Fprintf(&c.b, "%s %s %s %s %s %s c\n", f2(x-r), f2(y-k), f2(x-k), f2(y-r), f2(x), f2(y-r))
		fmt.Fprintf(&c.b, "%s %s %s %s %s %s c\n", f2(x+k), f2(y-r), f2(x+r), f2(y-k), f2(x+r), f2(y))
	}
	c.b.WriteString("f\nQ\n")
}

// winAnsi encodes text for the standard PDF fonts; unsupported runes become '?'.
func winAnsi(s string) string {
	var sb strings.Builder
	for _, r := range s {
		switch {
		case r == '(' || r == ')' || r == '\\':
			sb.WriteByte('\\')
			sb.WriteRune(r)
		case r >= 32 && r < 127:
			sb.WriteRune(r)
		case r == '×':
			sb.WriteString(`\327`)
		case r == '·':
			sb.WriteString(`\267`)
		case r == '–':
			sb.WriteString(`\226`)
		case r == '—':
			sb.WriteString(`\227`)
		case r == 'µ':
			sb.WriteString(`\265`)
		case r == '≥':
			sb.WriteString(">=")
		default:
			sb.WriteByte('?')
		}
	}
	return sb.String()
}

func (c *pdfCanvas) text(x, y float64, s string, size float64, bold bool, color string, anchor, base byte) {
	w := textWidth(s, size, bold)
	switch anchor {
	case 'c':
		x -= w / 2
	case 'r':
		x -= w
	}
	switch base {
	case 'm':
		y += 0.35 * size
	case 't':
		y += 0.8 * size
	}
	font := "/F1"
	if bold {
		font = "/F2"
	}
	c.b.WriteString("q\n" + c.color(color, false))
	fmt.Fprintf(&c.b, "BT %s %s Tf 1 0 0 -1 %s %s Tm (%s) Tj ET\nQ\n", font, f2(size), f2(x), f2(y), winAnsi(s))
}

func (c *pdfCanvas) clip(x, y, w, h float64) {
	fmt.Fprintf(&c.b, "q\n%s %s %s %s re W n\n", f2(x), f2(y), f2(w), f2(h))
}

func (c *pdfCanvas) unclip() { c.b.WriteString("Q\n") }

func (c *pdfCanvas) finish() []byte {
	var out bytes.Buffer
	var offs []int
	obj := func(body string) {
		offs = append(offs, out.Len())
		fmt.Fprintf(&out, "%d 0 obj\n%s\nendobj\n", len(offs), body)
	}
	out.WriteString("%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
	names := make([]string, 0, len(c.alphas))
	for k := range c.alphas {
		names = append(names, k)
	}
	sort.Slice(names, func(i, j int) bool { return c.alphas[names[i]] < c.alphas[names[j]] })
	var gs strings.Builder
	for i, k := range names {
		fmt.Fprintf(&gs, "/%s %d 0 R ", c.alphas[k], 7+i)
	}
	obj("<< /Type /Catalog /Pages 2 0 R >>")
	obj("<< /Type /Pages /Kids [3 0 R] /Count 1 >>")
	obj(fmt.Sprintf("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %s %s] /Contents 4 0 R /Resources << /Font << /F1 5 0 R /F2 6 0 R >> /ExtGState << %s>> >> >>", f2(c.w), f2(c.h), gs.String()))
	content := c.b.Bytes()
	offs = append(offs, out.Len())
	fmt.Fprintf(&out, "4 0 obj\n<< /Length %d >>\nstream\n", len(content))
	out.Write(content)
	out.WriteString("\nendstream\nendobj\n")
	obj("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>")
	obj("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>")
	for _, k := range names {
		p := strings.Split(k, "/")
		obj(fmt.Sprintf("<< /Type /ExtGState /ca %s /CA %s >>", p[0], p[1]))
	}
	xref := out.Len()
	fmt.Fprintf(&out, "xref\n0 %d\n0000000000 65535 f \n", len(offs)+1)
	for _, o := range offs {
		fmt.Fprintf(&out, "%010d 00000 n \n", o)
	}
	fmt.Fprintf(&out, "trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n", len(offs)+1, xref)
	return out.Bytes()
}

// Helvetica advance widths (1/1000 em) for ASCII 32..126.
var helvW = [95]uint16{278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278,
	556, 556, 556, 556, 556, 556, 556, 556, 556, 556,
	278, 278, 584, 584, 584, 556, 1015,
	667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611,
	278, 278, 278, 469, 556, 333,
	556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500,
	334, 260, 334, 584}

func textWidth(s string, size float64, bold bool) float64 {
	var w float64
	for _, r := range s {
		switch {
		case r >= 32 && r < 127:
			w += float64(helvW[r-32])
		case r == '×':
			w += 584
		case r == '·':
			w += 278
		case r < 0x2E80:
			w += 600
		default:
			w += 1000 // CJK / full width
		}
	}
	if bold {
		w *= 1.06
	}
	return w * size / 1000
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

func fmtPosG(g, step float64) string {
	if step >= 1e5 && g >= 1e6 && math.Mod(g, 1e6) == 0 {
		return fmtIntG(g/1e6) + " Mb"
	}
	if step >= 1e6 {
		d := max(0, -int(math.Floor(math.Log10(step/1e6)+1e-9)))
		return trimZeros(strconv.FormatFloat(g/1e6, 'f', d, 64)) + " Mb"
	}
	if step >= 1e3 && g >= 1e4 {
		d := max(0, -int(math.Floor(math.Log10(step/1e3)+1e-9)))
		return trimZeros(strconv.FormatFloat(g/1e3, 'f', d, 64)) + " kb"
	}
	return fmtIntG(g)
}

func heatColorG(th plotTheme, f float64) string {
	st := th.heat
	f = math.Max(0, math.Min(1, f)) * float64(len(st)-1)
	i := min(len(st)-2, int(math.Floor(f)))
	t := f - float64(i)
	a, _ := strconv.ParseUint(st[i][1:], 16, 32)
	b, _ := strconv.ParseUint(st[i+1][1:], 16, 32)
	ch := func(sh uint) int {
		return int(math.Round(float64(a>>sh&255)*(1-t) + float64(b>>sh&255)*t))
	}
	return fmt.Sprintf("rgb(%d,%d,%d)", ch(16), ch(8), ch(0))
}

// ---------------------------------------------------------------- rendering

type plotLabels struct {
	mean, median, cov, genes, gc, yTop, regionGenes, noGenes string
}

var plotText = map[string]plotLabels{
	"zh": {"均值", "中位数", "覆盖度", "基因", "GC 含量 (%)", "Y 上限 %s（部分高峰超出）", "本区域 %d 个", "本区域没有基因"},
	"en": {"mean", "median", "coverage", "Genes", "GC (%)", "y max %s (some peaks clipped)", "%d in view", "no genes in view"},
}

type geneItem struct {
	g                *Gene
	idx              int
	x0, x1, lx0, lx1 float64
	row              int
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

// renderPlot draws one region. Returns the drawing (SVG or PDF bytes).
func renderPlot(o *plotOpts, pd *plotData, title, hlGene, format string) []byte {
	th := plotThemes[o.Theme]
	lang := o.Lang
	if format == "pdf" {
		lang = "en"
	}
	tx := plotText[lang]
	W := float64(o.Width)
	X0, X1 := pmLeft, W-pmRight
	span := float64(pd.end - pd.start)
	g2px := func(g float64) float64 { return X0 + (g-float64(pd.start))/span*(X1-X0) }
	unitRange := func(i int) (float64, float64) {
		if pd.ux != nil {
			return pd.ux[2*i], pd.ux[2*i+1]
		}
		a := (pd.fu + int64(i)) * pd.unit
		return float64(max(a, pd.start)), float64(min(a+pd.unit, pd.end))
	}
	pxPerUnit := (X1 - X0) / (span / float64(pd.unit))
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
	lineW := 2.0
	if pxPerUnit < 1.5 && !overlay {
		lineW = 1.25
	}
	ptR := math.Max(1.8, math.Min(4.5, pxPerUnit*0.35))
	markAlpha := 1.0
	if style == "point" {
		markAlpha = 0.75
		if pd.n > 3000 {
			markAlpha = 0.45
		}
	}
	if o.Smooth > 1 {
		markAlpha *= 0.5
	}

	// gene packing
	var items []geneItem
	rows := 0
	if o.Annot != nil {
		withLabels := len(pd.genes) <= 200
		for _, gi := range pd.genes {
			g := &o.Annot.Genes[gi]
			x0, x1 := g2px(float64(max(g.Start, pd.start))), g2px(float64(min(g.End, pd.end)))
			lw := textWidth(g.Name, 11, false)
			cx := (x0 + x1) / 2
			it := geneItem{g: g, idx: gi, x0: x0, x1: x1, lx0: x0, lx1: x1}
			if withLabels {
				it.lx0, it.lx1 = math.Min(x0, cx-lw/2), math.Max(x1, cx+lw/2)
			}
			items = append(items, it)
		}
		sort.Slice(items, func(i, j int) bool { return items[i].lx0 < items[j].lx0 })
		var rowEnd []float64
		for i := range items {
			r := -1
			for k, e := range rowEnd {
				if e+8 <= items[i].lx0 {
					r = k
					break
				}
			}
			if r < 0 {
				r = len(rowEnd)
				rowEnd = append(rowEnd, 0)
			}
			rowEnd[r] = items[i].lx1
			items[i].row = r
		}
		rows = max(1, min(len(rowEnd), pMaxRows))
	}

	// layout
	ntr := len(pd.tracks)
	npan := ntr
	if overlay {
		npan = 1
	}
	h := float64(o.TrackH)
	if h <= 0 {
		h = 150
		if ntr > 3 {
			h = 110
		}
	}
	if heat && !overlay && o.TrackH <= 0 {
		h = 30
	}
	type panel struct{ y0, h, head float64 }
	var panels []panel
	y := pmTop
	for i := 0; i < npan; i++ {
		panels = append(panels, panel{y + pmHead, h, y})
		y += pmHead + h + pmGap
	}
	var gcP, anP *panel
	if pd.gc != nil {
		gcP = &panel{y + pmHead, 64, y}
		y += pmHead + 64 + pmGap
	}
	if o.Annot != nil {
		anP = &panel{y + pmHead, float64(rows)*pRowH + 4, y}
		y += pmHead + anP.h + pmGap
	}
	H := y - pmGap + pmBottom + 18
	var cv canvas
	if format == "pdf" {
		cv = newPDF(W, H)
	} else {
		cv = newSVG(W, H)
	}
	cv.rect(0, 0, W, H, th.surface, 1)

	var groups [][]*plotTrack
	if overlay {
		groups = [][]*plotTrack{pd.tracks}
	} else {
		for _, t := range pd.tracks {
			groups = append(groups, []*plotTrack{t})
		}
	}
	shared := 0.0
	if o.YMode == "shared" || overlay || heat {
		shared = o.yLimit(pd.tracks)
	}
	for gi, grp := range groups {
		P := panels[gi]
		ymaxRaw := shared
		if ymaxRaw == 0 {
			ymaxRaw = o.yLimit(grp)
		}
		ticks, top := o.yTicks(ymaxRaw)
		Y := func(v float64) float64 {
			var f float64
			if o.Log {
				f = math.Log10(1+math.Max(0, v)) / math.Log10(1+top)
			} else {
				f = v / top
			}
			return P.y0 + P.h - math.Max(0, math.Min(1, f))*P.h
		}
		base := P.y0 + P.h
		if !heat {
			for _, tv := range ticks {
				yy := math.Round(Y(tv)) + 0.5
				col := th.grid
				if tv == 0 {
					col = th.axis
				}
				cv.path([]pathOp{{'M', X0, yy}, {'L', X1, yy}}, "", 0, col, 1, 1)
				cv.text(X0-8, yy, fmtCompactG(tv), 11, false, th.ink2, 'r', 'm')
			}
		}
		// header
		hx, hy := X0, P.head+pmHead/2+1
		for _, t := range grp {
			if !heat {
				switch style {
				case "point":
					cv.circles([][2]float64{{hx + 6, hy}}, 3.5, t.color, 1)
				case "bar":
					cv.rect(hx+1, hy-5, 10, 10, t.color, 1)
				default:
					cv.path([]pathOp{{'M', hx, hy}, {'L', hx + 12, hy}}, "", 0, t.color, 1, 2)
					if style == "pointline" {
						cv.circles([][2]float64{{hx + 6, hy}}, 3, t.color, 1)
					}
				}
				hx += 18
			}
			cv.text(hx, hy, t.name, 12, true, th.ink, 'l', 'm')
			hx += textWidth(t.name, 12, true) + 8
			st := t.stats
			sum := fmt.Sprintf("%s %s× · %s %s× · %s %.2f%%", tx.mean, fmtDepthG(st.Mean), tx.median, fmtDepthG(st.Median), tx.cov, st.Coverage)
			if t.err != "" {
				sum = "(" + t.err + ")"
			}
			cv.text(hx, hy, sum, 11, false, th.ink2, 'l', 'm')
			hx += textWidth(sum, 11, false) + 22
		}
		if heat && gi == 0 {
			lw := 110.0
			topS := fmtCompactG(top) + "×"
			lx := X1 - lw - textWidth(topS, 11, false) - 6
			cv.text(lx-4, hy, "0", 11, false, th.ink2, 'r', 'm')
			for q := 0; q < 44; q++ {
				cv.rect(lx+float64(q)*lw/44, hy-4, lw/44+0.5, 8, heatColorG(th, float64(q)/43), 1)
			}
			cv.text(lx+lw+4, hy, topS, 11, false, th.ink2, 'l', 'm')
		} else if !heat && !overlay && !o.Log {
			clip := false
			for _, t := range grp {
				for _, v := range t.mean {
					if v > top {
						clip = true
						break
					}
				}
			}
			if clip {
				cv.text(X1, hy, fmt.Sprintf(tx.yTop, fmtCompactG(top)), 11, false, th.ink2, 'r', 'm')
			}
		}
		cv.clip(X0, P.y0-1, X1-X0, P.h+1)
		for _, t := range grp {
			if pd.n == 0 {
				continue
			}
			col := t.color
			cx := func(i int) float64 { a, b := unitRange(i); return (g2px(a) + g2px(b)) / 2 }
			if heat {
				fv := func(v float64) float64 {
					if o.Log {
						return math.Log10(1+math.Max(0, v)) / math.Log10(1+top)
					}
					return v / top
				}
				runStart, runEnd, runCol := -1.0, 0.0, ""
				flush := func() {
					if runStart >= 0 {
						cv.rect(runStart, P.y0, math.Max(runEnd-runStart, 0.75), P.h, runCol, 1)
					}
				}
				for i := 0; i < pd.n; i++ {
					a, b := unitRange(i)
					xa, xb := g2px(a), g2px(b)
					c := heatColorG(th, math.Round(math.Max(0, math.Min(1, fv(t.mean[i])))*96)/96)
					if c == runCol && math.Abs(xa-runEnd) < 0.01 {
						runEnd = xb
						continue
					}
					flush()
					runStart, runEnd, runCol = xa, xb, c
				}
				flush()
				continue
			}
			var envLo, envHi []float64
			if o.Env == "base" {
				envLo, envHi = t.minD, t.maxD
			} else if o.Env == "bin" && t.minM != nil {
				envLo, envHi = t.minM, t.maxM
			}
			step := func(arr []float64, rev bool) []pathOp {
				var p []pathOp
				if !rev {
					for i := 0; i < pd.n; i++ {
						a, b := unitRange(i)
						yv := Y(arr[i])
						p = append(p, pathOp{'L', g2px(a), yv}, pathOp{'L', g2px(b), yv})
					}
				} else {
					for i := pd.n - 1; i >= 0; i-- {
						a, b := unitRange(i)
						yv := Y(arr[i])
						p = append(p, pathOp{'L', g2px(b), yv}, pathOp{'L', g2px(a), yv})
					}
				}
				return p
			}
			if envHi != nil && style != "bar" {
				p := step(envHi, false)
				p[0].op = 'M'
				p = append(p, step(envLo, true)...)
				p = append(p, pathOp{op: 'Z'})
				a := 0.18
				if overlay {
					a = 0.10
				}
				cv.path(p, col, a, "", 0, 0)
			}
			switch style {
			case "bar":
				for i := 0; i < pd.n; i++ {
					a, b := unitRange(i)
					xa, xb := g2px(a), g2px(b)
					w := xb - xa
					gap := 0.0
					if w >= 10 {
						gap = 2
					} else if w >= 4 {
						gap = 1
					}
					yv := Y(t.mean[i])
					if base-yv > 0.2 {
						cv.rect(xa+gap/2, yv, w-gap, base-yv, col, markAlpha)
					}
				}
			case "area", "step":
				p := step(t.mean, false)
				p[0].op = 'M'
				if style == "area" {
					a, _ := unitRange(0)
					_, b := unitRange(pd.n - 1)
					fp := append([]pathOp{{'M', g2px(a), base}}, p...)
					fp[1].op = 'L'
					fp = append(fp, pathOp{'L', g2px(b), base}, pathOp{op: 'Z'})
					fa := 0.12
					if overlay {
						fa = 0.06
					}
					cv.path(fp, col, fa*markAlpha, "", 0, 0)
				}
				cv.path(p, "", 0, col, markAlpha, lineW)
			default: // line, point, pointline
				var pl []pathOp
				var pts [][2]float64
				for i := 0; i < pd.n; i++ {
					x, yv := cx(i), Y(t.mean[i])
					op := byte('L')
					if i == 0 {
						op = 'M'
					}
					pl = append(pl, pathOp{op, x, yv})
					pts = append(pts, [2]float64{x, yv})
				}
				switch style {
				case "line":
					cv.path(pl, "", 0, col, markAlpha, lineW)
				case "pointline":
					cv.path(pl, "", 0, col, markAlpha*0.55, math.Max(0.75, lineW*0.5))
				}
				if style == "point" || style == "pointline" {
					if style == "pointline" && ptR >= 3.5 && pd.n < 400 {
						cv.circles(pts, ptR+1.5, th.surface, 1)
					}
					cv.circles(pts, ptR, col, markAlpha)
				}
			}
			if o.Smooth > 1 {
				sm := smoothG(t.mean, o.Smooth)
				var pl []pathOp
				for i := range sm {
					op := byte('L')
					if i == 0 {
						op = 'M'
					}
					pl = append(pl, pathOp{op, cx(i), Y(sm[i])})
				}
				if !overlay {
					cv.path(pl, "", 0, th.surface, 1, math.Max(2, lineW)+2.5)
				}
				cv.path(pl, "", 0, col, 1, math.Max(2, lineW))
			}
			if o.MeanLine && !overlay && t.stats.Mean > 0 {
				yy := math.Round(Y(t.stats.Mean)) + 0.5
				cv.path([]pathOp{{'M', X0, yy}, {'L', X1, yy}}, "", 0, col, 0.75, 1)
			}
		}
		cv.unclip()
		if o.MeanLine && !overlay && !heat {
			for _, t := range grp {
				if t.stats.Mean <= 0 {
					continue
				}
				yy := Y(t.stats.Mean)
				if yy < P.y0+6 {
					continue
				}
				label := fmt.Sprintf("%s %s×", tx.mean, fmtDepthG(t.stats.Mean))
				w := textWidth(label, 11, false) + 8
				cv.rect(X1-w-2, yy-15, w, 13, th.surface, 0.85)
				cv.text(X1-6, yy-4, label, 11, false, th.ink2, 'r', 'b')
			}
		}
	}
	// GC panel
	if gcP != nil {
		P := *gcP
		Y := func(v float64) float64 { return P.y0 + P.h - math.Max(0, math.Min(1, v/100))*P.h }
		cv.text(X0, P.head+pmHead/2+1, tx.gc, 12, true, th.ink, 'l', 'm')
		for _, tv := range []float64{0, 50, 100} {
			yy := math.Round(Y(tv)) + 0.5
			col := th.grid
			if tv == 0 {
				col = th.axis
			}
			cv.path([]pathOp{{'M', X0, yy}, {'L', X1, yy}}, "", 0, col, 1, 1)
			cv.text(X0-8, yy, strconv.Itoa(int(tv)), 11, false, th.ink2, 'r', 'm')
		}
		cv.clip(X0, P.y0, X1-X0, P.h)
		var p []pathOp
		pen := false
		for i := 0; i < pd.n; i++ {
			if pd.gc[i] < 0 {
				pen = false
				continue
			}
			a, b := unitRange(i)
			yv := Y(pd.gc[i])
			op := byte('L')
			if !pen {
				op = 'M'
				pen = true
			}
			p = append(p, pathOp{op, g2px(a), yv}, pathOp{'L', g2px(b), yv})
		}
		cv.path(p, "", 0, th.ink2, 1, 1.5)
		cv.unclip()
	}
	// gene panel
	if anP != nil {
		P := *anP
		hy := P.head + pmHead/2 + 1
		cv.text(X0, hy, tx.genes, 12, true, th.ink, 'l', 'm')
		note := fmt.Sprintf(tx.regionGenes, len(items))
		if len(items) == 0 {
			note = tx.noGenes
		}
		cv.text(X0+textWidth(tx.genes, 12, true)+10, hy, note, 11, false, th.ink2, 'l', 'm')
		cv.clip(X0, P.y0-2, X1-X0, P.h+4)
		px := func(g int64) float64 { return g2px(float64(max(pd.start, min(pd.end, g)))) }
		for _, it := range items {
			if it.row >= pMaxRows {
				continue
			}
			g := it.g
			yc := math.Round(P.y0+float64(it.row)*pRowH+8) + 0.5
			hl := hlGene != "" && (g.ID == hlGene || strings.EqualFold(g.Name, hlGene))
			ink, ink2 := th.ink, th.ink2
			if hl {
				ink, ink2 = th.accent, th.accent
			}
			cv.path([]pathOp{{'M', it.x0, yc}, {'L', math.Max(it.x1, it.x0+1), yc}}, "", 0, ink2, 1, 1)
			drawn := false
			for _, x := range g.Exons {
				if x.E > pd.start && x.S < pd.end {
					a := px(x.S)
					cv.rect(a, yc-3.5, math.Max(1, px(x.E)-a), 7, ink2, 1)
					drawn = true
				}
			}
			for _, x := range g.CDS {
				if x.E > pd.start && x.S < pd.end {
					a := px(x.S)
					cv.rect(a, yc-5.5, math.Max(1, px(x.E)-a), 11, ink, 1)
					drawn = true
				}
			}
			if !drawn {
				cv.rect(it.x0, yc-3, math.Max(1, it.x1-it.x0), 6, ink2, 1)
			}
			if (g.Strand == '+' || g.Strand == '-') && it.x1-it.x0 > 28 {
				d := 1.0
				if g.Strand == '-' {
					d = -1
				}
				var p []pathOp
				for x := it.x0 + 14; x < it.x1-8; x += 26 {
					p = append(p, pathOp{'M', x - 2*d, yc - 3}, pathOp{'L', x + d, yc}, pathOp{'L', x - 2*d, yc + 3})
				}
				cv.path(p, "", 0, ink2, 1, 1)
			}
			lw := textWidth(g.Name, 11, false)
			if it.lx1-it.lx0 >= lw-0.5 {
				c := math.Max(X0+lw/2, math.Min(X1-lw/2, (it.x0+it.x1)/2))
				lc := th.ink2
				if hl {
					lc = th.accent
				}
				cv.text(c, yc+7, g.Name, 11, false, lc, 'c', 't')
			}
		}
		cv.unclip()
	}
	// x axis
	yAxis := y - pmGap + 4
	stepX := niceStepG(span / math.Max(2, (X1-X0)/120))
	for g := math.Ceil(float64(pd.start)/stepX) * stepX; g <= float64(pd.end); g += stepX {
		x := math.Round(g2px(g)) + 0.5
		cv.path([]pathOp{{'M', x, yAxis - 4}, {'L', x, yAxis}}, "", 0, th.axis, 1, 1)
		lab := fmtPosG(g, stepX)
		lw := textWidth(lab, 11, false)
		cv.text(math.Max(lw/2+2, math.Min(W-lw/2-2, x)), yAxis+2, lab, 11, false, th.ink2, 'c', 't')
	}
	cv.path([]pathOp{{'M', X0, yAxis - 4.5}, {'L', X1, yAxis - 4.5}}, "", 0, th.axis, 1, 1)
	if title != "" {
		cv.text(X0, H-8, title, 11, false, th.ink2, 'l', 'b')
	}
	return cv.finish()
}

func plotTitle(o *plotOpts, pd *plotData, name, lang string) string {
	where := fmt.Sprintf("%s:%s-%s", pd.chrom, fmtIntG(float64(pd.start+1)), fmtIntG(float64(pd.end)))
	if name != "" && !strings.Contains(name, ":") {
		where = name + " · " + where
	}
	f := o.Filter
	bin := "bin " + fmtBpG(float64(pd.bin))
	if pd.step > 0 {
		bin = fmt.Sprintf("窗口 %s · 步长 %s", fmtBpG(float64(pd.bin)), fmtBpG(float64(pd.step)))
		if lang == "en" {
			bin = fmt.Sprintf("window %s · step %s", fmtBpG(float64(pd.bin)), fmtBpG(float64(pd.step)))
		}
	}
	if lang == "en" {
		s := fmt.Sprintf("%s · %s · MAPQ>=%d · exclude flag %d", where, bin, f.MinMapQ, f.Excl)
		if f.CountDel {
			s += " · deletions counted"
		}
		if f.NoOverlap {
			s += " · mate overlap counted once"
		}
		return s + qualDesc(f, "en") + " · DepthTrace"
	}
	s := fmt.Sprintf("%s · %s · MAPQ≥%d · 排除flag %d", where, bin, f.MinMapQ, f.Excl)
	if f.CountDel {
		s += " · 计入缺失"
	}
	if f.NoOverlap {
		s += " · 去除配对重叠"
	}
	return s + qualDesc(f, "zh") + " · DepthTrace"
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
		add("一致度≥"+pct, "identity>="+pct)
	}
	if f.MinLen > 0 {
		l := fmtBpG(float64(f.MinLen))
		add("比对长度≥"+l, "aligned length>="+l)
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
