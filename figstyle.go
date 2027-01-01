package main

// The look of the figures, and what all of them share: a head line, panels
// one below the other on one coordinate axis, scales, reference lines with
// their names in the right margin, genes, and a caption that says how the
// numbers were made.
//
// Data are the only thing that is allowed to be loud: thin curves over a
// light wash, hairlines for the grid, text in two greys. Nothing is told by
// colour alone. In SVG every panel is a group with a name (id) and, for
// programs that read numbers from a figure, with data-x and data-y: two
// pixel positions and the coordinates or values they stand for.

import (
	"fmt"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
	"sync"
)

// The colours of samples and rules, in an order in which neighbours stay
// apart for readers with colour vision deficiencies too.
var plotPalette = map[string][]string{
	"light": {"#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"},
	"dark":  {"#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef", "#eb6263"},
}

type plotTheme struct {
	surface, ink, ink2, grid, axis string
	accent                         string // the gene that was asked for
	extra                          string // samples after the eighth
	exon, intron                   string
	heat                           []string // depth: none to much
	short                          []string // coverage below what is wanted: little missing to everything
	enough, na                     string
}

var plotThemes = map[string]plotTheme{
	"light": {surface: "#ffffff", ink: "#191919", ink2: "#5f6368", grid: "#ebebeb", axis: "#a9adb2", accent: "#257de0", extra: "#8a8a8a",
		exon: "#3f5673", intron: "#8c9bad",
		heat:   []string{"#f3f8fe", "#c6ddf8", "#86b6ef", "#3f87de", "#1d58ad", "#0b2c60"},
		short:  []string{"#fbd9c5", "#f7ab86", "#ee7a50", "#d74b30", "#a82a20", "#6e1414"},
		enough: "#e9eff6", na: "#dcdcdc"},
	"dark": {surface: "#191919", ink: "#efefef", ink2: "#a3a6aa", grid: "#2c2c2c", axis: "#5a5d61", accent: "#338ced", extra: "#7a7a7a",
		exon: "#a9bcd3", intron: "#66768a",
		heat:   []string{"#1c232c", "#1e3b60", "#2861a6", "#4a8fe1", "#8fc0f4", "#e0eefd"},
		short:  []string{"#4a2a1f", "#7d3a25", "#b04c2c", "#dc6a42", "#f29a76", "#fcd3bf"},
		enough: "#232b34", na: "#3a3a3a"},
}

// figColors are the colours of a comparison: what the rules (or files) A and
// B count, and the states at a threshold.
type figColors struct{ a, b, cnt, below, above, low, ok string }

var figPal = map[string]figColors{
	"light": {"#257de0", "#f47230", "#00b894", "#d62839", "#7a4a9e", "#8a8a8a", "#e3eae3"},
	"dark":  {"#338ced", "#e76624", "#00a888", "#eb6263", "#9887ef", "#565656", "#28302a"},
}

// Sizes in pixels.
const (
	fzTitle = 14.0
	fzHead  = 12.0
	fzText  = 11.0
	fzTick  = 10.5
	fzNote  = 10.0

	lwCurve = 1.1

	pLeft  = 62.0 // name and numbers of the scale
	pRight = 54.0 // names of reference lines
	pTop   = 12.0
	pTitle = 26.0
	pHead  = 22.0 // the line above a panel
	pGap   = 14.0

	geneRowH    = 27.0
	maxGeneRows = 10
)

// plotWidth is the width of the data in a figure.
func plotWidth(width int) float64 { return float64(width) - pLeft - pRight }

// page is a figure while it is drawn, from top to bottom.
type page struct {
	cv         canvas
	th         plotTheme
	lang       string // of the text; the fonts of PDF have no Chinese
	pdf        bool
	W, X0, X1  float64 // the data are between X0 and X1
	y          float64 // where the next part begins
	chrom      string
	start, end int64
	letters    bool // a, b, c ... beside the panels
	nletter    int
}

func newPage(format, theme, lang string, width float64) *page {
	p := &page{th: plotThemes[theme], lang: lang, W: width, X0: pLeft, X1: width - pRight, y: pTop}
	if format == "pdf" {
		p.cv, p.pdf, p.lang = newPDF(width), true, "en"
	} else {
		p.cv = newSVG(width)
	}
	return p
}

// view sets the coordinates that the x axis shows.
func (p *page) view(chrom string, start, end int64) { p.chrom, p.start, p.end = chrom, start, end }

// px is the position of a coordinate.
func (p *page) px(g float64) float64 {
	return p.X0 + (g-float64(p.start))/float64(p.end-p.start)*(p.X1-p.X0)
}

// tr picks the language.
func (p *page) tr(zh, en string) string {
	if p.lang == "en" {
		return en
	}
	return zh
}

func (p *page) finish() []byte {
	if c, ok := p.cv.(*pdfCanvas); ok && c.lost > 0 {
		noteLost.Do(func() {
			fmt.Fprintln(os.Stderr, "提示: PDF 的标准字体没有中文等字符，名称中的这些字符显示为 ?；可改用英文名称，或输出 SVG")
		})
	}
	return p.cv.finish(math.Ceil(p.y), p.th.surface)
}

var noteLost sync.Once

// title is the head line of the figure: the name of the region, or a gene,
// and where it is.
func (p *page) title(name string) {
	where := fmt.Sprintf("%s:%s–%s", p.chrom, fmtIntG(float64(p.start+1)), fmtIntG(float64(p.end)))
	size := fmtBpG(float64(p.end - p.start))
	if name == "" || strings.Contains(name, ":") || name == p.chrom {
		p.titleLine(where, size)
	} else {
		p.titleLine(name, where+" · "+size)
	}
}

func (p *page) titleLine(name, note string) {
	y := p.y + pTitle/2 - 3
	name = clipText(name, fzTitle, fBold, p.X1-p.X0)
	p.cv.text(p.X0, y, name, fzTitle, fBold, p.th.ink, 'l', 'm')
	x := p.X0 + textWidth(name, fzTitle, fBold) + 10
	if w := p.X1 - x; w > 40 {
		p.cv.text(x, y+0.5, clipText(note, fzText, fRegular, w), fzText, fRegular, p.th.ink2, 'l', 'm')
	}
	p.y += pTitle
}

// head makes room for the line above a panel and returns its middle.
func (p *page) head() float64 {
	y := p.y + pHead/2 - 2
	if p.letters {
		p.cv.text(8, y, string(rune('a'+p.nletter%26)), fzTitle, fBold, p.th.ink, 'l', 'm')
		p.nletter++
	}
	p.y += pHead
	return y
}

// headText writes the name of a panel and a remark, and returns where they
// end.
func (p *page) headText(x, y float64, name, note string) float64 {
	name = clipText(name, fzHead, fBold, p.X1-x)
	p.cv.text(x, y, name, fzHead, fBold, p.th.ink, 'l', 'm')
	x += textWidth(name, fzHead, fBold)
	if note != "" && p.X1-x > 50 {
		note = clipText(note, fzText, fRegular, p.W-8-x)
		p.cv.text(x+8, y, note, fzText, fRegular, p.th.ink2, 'l', 'm')
		x += 8 + textWidth(note, fzText, fRegular)
	}
	return x
}

// keyBox and keyLine are the entries of a legend; they return where the next
// one begins.
func (p *page) keyBox(x, y float64, color string, alpha float64, text string) float64 {
	p.cv.round(x, y-4.5, 9, 9, 2, color, alpha)
	return p.keyText(x+14, y, text)
}

func (p *page) keyLine(x, y float64, color string, width float64, text string) float64 {
	p.cv.path([]pathOp{{'M', x, y}, {'L', x + 13, y}}, "", 0, color, 1, width)
	return p.keyText(x+18, y, text)
}

func (p *page) keyText(x, y float64, text string) float64 {
	p.cv.text(x, y, text, fzText, fRegular, p.th.ink2, 'l', 'm')
	return x + textWidth(text, fzText, fRegular) + 16
}

func keyWidth(text string) float64 { return 34 + textWidth(text, fzText, fRegular) }

// scale draws the grid and the numbers of a panel; name stands along it.
func (p *page) scale(y0, h float64, ticks []float64, Y func(float64) float64, format func(float64) string, name string) {
	for _, v := range ticks {
		y := math.Round(Y(v)) + 0.5
		col := p.th.grid
		if v == 0 {
			col = p.th.axis
		}
		p.cv.hline(p.X0, p.X1, y, col, 1, false)
		p.cv.text(p.X0-7, y, format(v), fzTick, fRegular, p.th.ink2, 'r', 'm')
	}
	if name != "" && h >= textWidth(name, fzText, fRegular) {
		p.cv.vtext(13, y0+h/2, name, fzText, p.th.ink2)
	}
}

// panel opens the group of a panel with a linear scale: value top at y0, and
// bottom h below.
func (p *page) panel(id, name string, y0, h, bottom, top float64) {
	p.cv.open(id, "data-name", name, "data-x", fmt.Sprintf("%s %s %d %d", f2(p.X0), f2(p.X1), p.start, p.end),
		"data-y", fmt.Sprintf("%s %s %s %s", f2(y0+h), f2(y0), trimZeros(strconv.FormatFloat(bottom, 'f', 6, 64)), trimZeros(strconv.FormatFloat(top, 'f', 6, 64))))
}

// refLine is a dashed line with one or two lines of text in the margin.
func (p *page) refLine(y float64, text ...string) {
	y = math.Round(y) + 0.5
	p.cv.hline(p.X0, p.X1, y, p.th.ink2, 1, true)
	y -= 5.5 * float64(len(text)-1)
	for i, s := range text {
		p.cv.text(p.X1+6, y+11*float64(i), s, fzTick, fRegular, p.th.ink2, 'l', 'm')
	}
}

// thresholds draws reference lines at depths up to top; labels that would
// touch are left out from the second on.
func (p *page) thresholds(thr []int, top float64, Y func(float64) float64) {
	last := math.Inf(1)
	for _, T := range slicesSorted(thr) {
		if v := float64(T); v <= top {
			y := math.Round(Y(v)) + 0.5
			p.cv.hline(p.X0, p.X1, y, p.th.ink2, 1, true)
			if last-y >= 11 {
				p.cv.text(p.X1+6, y, fmt.Sprintf("%d×", T), fzTick, fBold, p.th.ink, 'l', 'm')
				last = y
			}
		}
	}
}

func slicesSorted(v []int) []int {
	w := append([]int(nil), v...)
	sort.Ints(w)
	return w
}

// xAxis draws the coordinates below the last panel.
func (p *page) xAxis() {
	// round steps at least 70 px apart, or more if the numbers are long
	perPx := float64(p.end-p.start) / (p.X1 - p.X0)
	step, unit, name, digits := 1.0, 1.0, "bp", 0
	label := func(g float64) string {
		i, frac, _ := strings.Cut(strconv.FormatFloat(g/unit, 'f', digits, 64), ".")
		v, _ := strconv.ParseFloat(i, 64)
		if frac != "" {
			return fmtIntG(v) + "." + frac
		}
		return fmtIntG(v)
	}
	for w := 70.0; ; w *= 1.5 {
		step = math.Max(1, niceStepG(perPx*w))
		switch {
		case step >= 1e5:
			unit, name = 1e6, "Mb"
		case step >= 1e3:
			unit, name = 1e3, "kb"
		}
		digits = max(0, -int(math.Floor(math.Log10(step/unit)+1e-9)))
		if textWidth(label(float64(p.end)), fzTick, fRegular)+16 < step/perPx || w > p.X1-p.X0 {
			break
		}
	}
	p.cv.open("x-axis")
	y := math.Round(p.y-pGap+7) + 0.5
	p.cv.hline(p.X0, p.X1, y, p.th.axis, 1, false)
	var marks []pathOp
	for g := math.Ceil(float64(p.start)/step) * step; g <= float64(p.end)+1e-6; g += step {
		x := math.Round(p.px(g)) + 0.5
		marks = append(marks, pathOp{'M', x, y}, pathOp{'L', x, y + 4})
		p.cv.text(x, y+6.5, label(g), fzTick, fRegular, p.th.ink2, 'c', 't')
	}
	p.cv.path(marks, "", 0, p.th.axis, 1, 1)
	p.cv.text((p.X0+p.X1)/2, y+20.5, fmt.Sprintf(p.tr("%s 上的位置 (%s)", "Position on %s (%s)"), p.chrom, name), fzText, fRegular, p.th.ink2, 'c', 't')
	p.cv.close()
	p.y = y + 35
}

// caption says how the figure was made; it takes as many lines as it needs.
func (p *page) caption(s string) {
	if s == "" {
		p.y += 6
		return
	}
	w := p.W - p.X0 - 8
	line := ""
	y := p.y + 5
	flush := func() {
		p.cv.text(p.X0, y, clipText(line, fzNote, fRegular, w), fzNote, fRegular, p.th.ink2, 'l', 't')
		y += 14
	}
	p.cv.open("caption")
	for _, part := range strings.Split(s, " · ") {
		next := part
		if line != "" {
			next = line + " · " + part
		}
		if line != "" && textWidth(next, fzNote, fRegular) > w {
			flush()
			next = part
		}
		line = next
	}
	flush()
	p.cv.close()
	p.y = y + 4
}

// clipText shortens s to a width.
func clipText(s string, size float64, face byte, w float64) string {
	w *= 0.95 // the font may be a little wider than Helvetica
	if textWidth(s, size, face) <= w {
		return s
	}
	r := []rune(s)
	for len(r) > 1 && textWidth(string(r)+"...", size, face) > w {
		r = r[:len(r)-1]
	}
	return strings.TrimRight(string(r), " ·,") + "..."
}

// heatColor is a colour of a ramp, f from 0 to 1.
func heatColorG(ramp []string, f float64) string {
	f = math.Max(0, math.Min(1, f)) * float64(len(ramp)-1)
	i := min(len(ramp)-2, int(math.Floor(f)))
	t := f - float64(i)
	a, _ := strconv.ParseUint(ramp[i][1:], 16, 32)
	b, _ := strconv.ParseUint(ramp[i+1][1:], 16, 32)
	ch := func(sh uint) int {
		return int(math.Round(float64(a>>sh&255)*(1-t) + float64(b>>sh&255)*t))
	}
	return fmt.Sprintf("#%02x%02x%02x", ch(16), ch(8), ch(0))
}

// ramp draws a colour scale of width w and returns where it ends.
func (p *page) ramp(x, y, w float64, ramp []string) float64 {
	const n = 40
	for q := 0; q < n; q++ {
		p.cv.rect(x+float64(q)*w/n, y-4, w/n+0.4, 8, heatColorG(ramp, float64(q)/(n-1)), 1)
	}
	return x + w
}

// ------------------------------------------------------------------ genes

type geneItem struct {
	g                *Gene
	x0, x1, lx0, lx1 float64
	row              int
}

// packGenes places the genes of a view in rows so that neither the genes nor
// their names overlap; rows is 0 without an annotation.
func (p *page) packGenes(an *Annotation, genes []int) (items []geneItem, rows int) {
	if an == nil {
		return nil, 0
	}
	withLabels := len(genes) <= 200
	for _, gi := range genes {
		g := &an.Genes[gi]
		x0, x1 := p.px(float64(max(g.Start, p.start))), p.px(float64(min(g.End, p.end)))
		lw := textWidth(g.Name, fzText, fItalic)
		cx := (x0 + x1) / 2
		it := geneItem{g: g, x0: x0, x1: x1, lx0: x0, lx1: x1}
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
	return items, max(1, min(len(rowEnd), maxGeneRows))
}

// genes draws the panel of genes: lines for introns with arrows for the
// strand, boxes for exons, higher ones for coding parts.
func (p *page) genes(an *Annotation, genes []int, hlGene string) {
	if an == nil {
		return
	}
	items, rows := p.packGenes(an, genes)
	p.cv.open("genes")
	hy := p.head()
	note := fmt.Sprintf(p.tr("本区域 %d 个", "%d in view"), len(items))
	if len(items) == 0 {
		note = p.tr("本区域没有基因", "none in view")
	}
	p.headText(p.X0, hy, p.tr("基因", "Genes"), note)
	y0, h := p.y, float64(rows)*geneRowH
	p.cv.clip(p.X0, y0-2, p.X1-p.X0, h+4)
	px := func(g int64) float64 { return p.px(float64(max(p.start, min(p.end, g)))) }
	for _, it := range items {
		if it.row >= maxGeneRows {
			continue
		}
		g := it.g
		yc := math.Round(y0+float64(it.row)*geneRowH+7) + 0.5
		exon, intron, name := p.th.exon, p.th.intron, p.th.ink2
		if hlGene != "" && (g.ID == hlGene || strings.EqualFold(g.Name, hlGene)) {
			exon, intron, name = p.th.accent, p.th.accent, p.th.accent
		}
		p.cv.hline(it.x0, math.Max(it.x1, it.x0+1), yc, intron, 1.1, false)
		var boxes [][2]float64 // where no arrow goes
		box := func(a, b int64, h, r float64) {
			if b <= p.start || a >= p.end {
				return
			}
			xa, xb := px(a), px(b)
			xb = math.Max(xb, xa+1)
			p.cv.round(xa, yc-h/2, xb-xa, h, r, exon, 1)
			boxes = append(boxes, [2]float64{xa, xb})
		}
		for _, x := range g.Exons {
			box(x.S, x.E, 5, 1)
		}
		for _, x := range g.CDS {
			box(x.S, x.E, 11, 1.5)
		}
		if len(boxes) == 0 && len(g.Exons) == 0 && len(g.CDS) == 0 {
			box(g.Start, g.End, 6, 1.5)
		}
		if (g.Strand == '+' || g.Strand == '-') && it.x1-it.x0 > 20 {
			d := 1.0
			if g.Strand == '-' {
				d = -1
			}
			var on, off []pathOp // on the line, and on wide boxes
			for x := it.x0 + 11; x < it.x1-6; x += 22 {
				a := []pathOp{{'M', x - 1.5*d, yc - 2.5}, {'L', x + 1.5*d, yc}, {'L', x - 1.5*d, yc + 2.5}}
				free, inside := true, false
				for _, b := range boxes {
					free = free && (x+4 < b[0] || x-4 > b[1])
					inside = inside || x-5 > b[0] && x+5 < b[1]
				}
				if free {
					on = append(on, a...)
				} else if inside {
					off = append(off, a...)
				}
			}
			p.cv.path(on, "", 0, intron, 1, 1)
			p.cv.path(off, "", 0, p.th.surface, 0.85, 1)
		}
		lw := textWidth(g.Name, fzText, fItalic)
		if it.lx1-it.lx0 >= lw-0.5 {
			c := math.Max(p.X0+lw/2, math.Min(p.X1-lw/2, (it.x0+it.x1)/2))
			p.cv.text(c, yc+7.5, g.Name, fzText, fItalic, name, 'c', 't')
		}
	}
	p.cv.unclip()
	p.cv.close()
	p.y += h + pGap - 4
}
