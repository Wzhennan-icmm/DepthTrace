package main

// What the figures are drawn on: SVG, or a page of PDF with the standard
// fonts. Coordinates are in pixels with y going down; the height of the
// figure is not needed before the end.

import (
	"bytes"
	"fmt"
	"math"
	"slices"
	"sort"
	"strconv"
	"strings"
)

type pathOp struct {
	op   byte // M L Z
	x, y float64
}

// Faces of a text.
const (
	fRegular byte = 'r'
	fBold    byte = 'b'
	fItalic  byte = 'i'
)

type canvas interface {
	rect(x, y, w, h float64, color string, alpha float64)
	// round is rect with round corners.
	round(x, y, w, h, r float64, color string, alpha float64)
	path(p []pathOp, fill string, fillAlpha float64, stroke string, strokeAlpha, width float64)
	// hline is a horizontal line, solid or dashed.
	hline(x0, x1, y float64, color string, width float64, dashed bool)
	circles(pts [][2]float64, r float64, color string, alpha float64)
	// text is anchored left, centre or right (l c r) and at its middle, top
	// or base line (m t b).
	text(x, y float64, s string, size float64, face byte, color string, anchor, base byte)
	// vtext reads upwards; x, y is its centre.
	vtext(x, y float64, s string, size float64, color string)
	clip(x, y, w, h float64)
	unclip()
	// open begins a named part of the figure, with attributes (name, value,
	// name, value ...) for programs that read it.
	open(id string, attrs ...string)
	close()
	finish(h float64, surface string) []byte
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

var xmlEscaper = strings.NewReplacer("&", "&amp;", "<", "&lt;", ">", "&gt;", `"`, "&quot;")

func xmlEsc(s string) string { return xmlEscaper.Replace(s) }

// -------------------------------------------------------------------- SVG

// Journals ask for Helvetica or Arial; the others are for Chinese.
const svgFont = `'Helvetica Neue', Helvetica, Arial, 'PingFang SC', 'Microsoft YaHei', 'Noto Sans CJK SC', 'Noto Sans SC', sans-serif`

type svgCanvas struct {
	w     float64
	b     bytes.Buffer
	defs  bytes.Buffer
	clips int
}

func newSVG(w float64) *svgCanvas { return &svgCanvas{w: w} }

func (c *svgCanvas) rect(x, y, w, h float64, color string, alpha float64) {
	fmt.Fprintf(&c.b, `<rect x="%s" y="%s" width="%s" height="%s" fill="%s"%s/>`+"\n", f2(x), f2(y), f2(w), f2(h), color, opacity("fill-opacity", alpha))
}

func (c *svgCanvas) round(x, y, w, h, r float64, color string, alpha float64) {
	if r = min(r, w/2, h/2); r < 0.25 {
		c.rect(x, y, w, h, color, alpha)
		return
	}
	fmt.Fprintf(&c.b, `<rect x="%s" y="%s" width="%s" height="%s" rx="%s" fill="%s"%s/>`+"\n", f2(x), f2(y), f2(w), f2(h), f2(r), color, opacity("fill-opacity", alpha))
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

func (c *svgCanvas) hline(x0, x1, y float64, color string, width float64, dashed bool) {
	d := ""
	if dashed {
		d = ` stroke-dasharray="6 4"`
	}
	fmt.Fprintf(&c.b, `<path d="M%s %sL%s %s" fill="none" stroke="%s" stroke-width="%s"%s/>`+"\n", f2(x0), f2(y), f2(x1), f2(y), color, f2(width), d)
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

func (c *svgCanvas) text(x, y float64, s string, size float64, face byte, color string, anchor, base byte) {
	a := map[byte]string{'c': ` text-anchor="middle"`, 'r': ` text-anchor="end"`}[anchor]
	dy := map[byte]string{'m': ` dy="0.35em"`, 't': ` dy="0.8em"`}[base]
	f := map[byte]string{fBold: ` font-weight="600"`, fItalic: ` font-style="italic"`}[face]
	fmt.Fprintf(&c.b, `<text x="%s" y="%s"%s%s font-size="%s"%s fill="%s">%s</text>`+"\n", f2(x), f2(y), dy, a, f2(size), f, color, xmlEsc(s))
}

func (c *svgCanvas) vtext(x, y float64, s string, size float64, color string) {
	fmt.Fprintf(&c.b, `<text transform="translate(%s %s) rotate(-90)" dy="0.35em" text-anchor="middle" font-size="%s" fill="%s">%s</text>`+"\n", f2(x), f2(y), f2(size), color, xmlEsc(s))
}

func (c *svgCanvas) clip(x, y, w, h float64) {
	c.clips++
	fmt.Fprintf(&c.defs, `<clipPath id="c%d"><rect x="%s" y="%s" width="%s" height="%s"/></clipPath>`, c.clips, f2(x), f2(y), f2(w), f2(h))
	fmt.Fprintf(&c.b, `<g clip-path="url(#c%d)">`+"\n", c.clips)
}

func (c *svgCanvas) unclip() { c.b.WriteString("</g>\n") }

func (c *svgCanvas) open(id string, attrs ...string) {
	fmt.Fprintf(&c.b, `<g id="%s"`, xmlEsc(id))
	for i := 0; i+1 < len(attrs); i += 2 {
		fmt.Fprintf(&c.b, ` %s="%s"`, attrs[i], xmlEsc(attrs[i+1]))
	}
	c.b.WriteString(">\n")
}

func (c *svgCanvas) close() { c.b.WriteString("</g>\n") }

func (c *svgCanvas) finish(h float64, surface string) []byte {
	var out bytes.Buffer
	fmt.Fprintf(&out, `<svg xmlns="http://www.w3.org/2000/svg" width="%s" height="%s" viewBox="0 0 %s %s" font-family="%s">`+"\n", f2(c.w), f2(h), f2(c.w), f2(h), xmlEsc(svgFont))
	fmt.Fprintf(&out, "<defs>%s</defs>\n", c.defs.String())
	fmt.Fprintf(&out, `<rect width="%s" height="%s" fill="%s"/>`+"\n", f2(c.w), f2(h), surface)
	out.Write(c.b.Bytes())
	out.WriteString("</svg>\n")
	return out.Bytes()
}

// -------------------------------------------------------------------- PDF

// pdfCanvas writes a single page with the standard Helvetica fonts. The page
// is flipped once, at the beginning, because y goes up in PDF.
type pdfCanvas struct {
	w      float64
	b      bytes.Buffer
	alphas map[string]string
	lost   int // characters that the fonts do not have
}

func newPDF(w float64) *pdfCanvas { return &pdfCanvas{w: w, alphas: map[string]string{}} }

func (c *pdfCanvas) point(o pathOp, end string) {
	b := append(appendF2(c.b.AvailableBuffer(), o.x), ' ')
	c.b.Write(append(appendF2(b, o.y), end...))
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
	f3 := func(v float64) string { return trimZeros(strconv.FormatFloat(v, 'f', 3, 64)) }
	return fmt.Sprintf("%s %s %s %s\n", f3(r), f3(g), f3(b), op)
}

func (c *pdfCanvas) rect(x, y, w, h float64, color string, alpha float64) {
	c.b.WriteString("q\n" + c.gs(alpha, 1) + c.color(color, false))
	fmt.Fprintf(&c.b, "%s %s %s %s re f\nQ\n", f2(x), f2(y), f2(w), f2(h))
}

// curve writes a Bézier curve.
func (c *pdfCanvas) curve(v ...float64) {
	for _, x := range v {
		c.b.WriteString(f2(x) + " ")
	}
	c.b.WriteString("c\n")
}

func (c *pdfCanvas) round(x, y, w, h, r float64, color string, alpha float64) {
	if r = min(r, w/2, h/2); r < 0.25 {
		c.rect(x, y, w, h, color, alpha)
		return
	}
	k := r * (1 - 0.5523)
	c.b.WriteString("q\n" + c.gs(alpha, 1) + c.color(color, false))
	fmt.Fprintf(&c.b, "%s %s m\n%s %s l\n", f2(x+r), f2(y), f2(x+w-r), f2(y))
	c.curve(x+w-k, y, x+w, y+k, x+w, y+r)
	fmt.Fprintf(&c.b, "%s %s l\n", f2(x+w), f2(y+h-r))
	c.curve(x+w, y+h-k, x+w-k, y+h, x+w-r, y+h)
	fmt.Fprintf(&c.b, "%s %s l\n", f2(x+r), f2(y+h))
	c.curve(x+k, y+h, x, y+h-k, x, y+h-r)
	fmt.Fprintf(&c.b, "%s %s l\n", f2(x), f2(y+r))
	c.curve(x, y+k, x+k, y, x+r, y)
	c.b.WriteString("f\nQ\n")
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

func (c *pdfCanvas) hline(x0, x1, y float64, color string, width float64, dashed bool) {
	c.b.WriteString("q\n0 J\n" + c.color(color, true))
	if dashed {
		c.b.WriteString("[6 4] 0 d\n")
	}
	fmt.Fprintf(&c.b, "%s w\n%s %s m\n%s %s l\nS\nQ\n", f2(width), f2(x0), f2(y), f2(x1), f2(y))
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
		c.curve(x+r, y+k, x+k, y+r, x, y+r)
		c.curve(x-k, y+r, x-r, y+k, x-r, y)
		c.curve(x-r, y-k, x-k, y-r, x, y-r)
		c.curve(x+k, y-r, x+r, y-k, x+r, y)
	}
	c.b.WriteString("f\nQ\n")
}

// winAnsi encodes text for the standard PDF fonts; unsupported runes become '?'.
func (c *pdfCanvas) winAnsi(s string) string {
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
		case r == '–', r == '−':
			sb.WriteString(`\226`)
		case r == '—':
			sb.WriteString(`\227`)
		case r == 'µ':
			sb.WriteString(`\265`)
		case r == '≥':
			sb.WriteString(">=")
		default:
			c.lost++
			sb.WriteByte('?')
		}
	}
	return sb.String()
}

func (c *pdfCanvas) text(x, y float64, s string, size float64, face byte, color string, anchor, base byte) {
	w := textWidth(s, size, face)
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
	font := map[byte]string{fBold: "/F2", fItalic: "/F3"}[face]
	if font == "" {
		font = "/F1"
	}
	c.b.WriteString("q\n" + c.color(color, false))
	fmt.Fprintf(&c.b, "BT %s %s Tf 1 0 0 -1 %s %s Tm (%s) Tj ET\nQ\n", font, f2(size), f2(x), f2(y), c.winAnsi(s))
}

func (c *pdfCanvas) vtext(x, y float64, s string, size float64, color string) {
	w := textWidth(s, size, fRegular)
	c.b.WriteString("q\n" + c.color(color, false))
	fmt.Fprintf(&c.b, "BT /F1 %s Tf 0 -1 -1 0 %s %s Tm (%s) Tj ET\nQ\n", f2(size), f2(x+0.35*size), f2(y+w/2), c.winAnsi(s))
}

func (c *pdfCanvas) clip(x, y, w, h float64) {
	fmt.Fprintf(&c.b, "q\n%s %s %s %s re W n\n", f2(x), f2(y), f2(w), f2(h))
}

func (c *pdfCanvas) unclip() { c.b.WriteString("Q\n") }

func (c *pdfCanvas) open(string, ...string) {}
func (c *pdfCanvas) close()                 {}

func (c *pdfCanvas) finish(h float64, surface string) []byte {
	body := c.b.Bytes()
	c.b = bytes.Buffer{}
	fmt.Fprintf(&c.b, "1 0 0 -1 0 %s cm\n1 j 1 J\n", f2(h))
	c.rect(0, 0, c.w, h, surface, 1)
	head := c.b.Bytes()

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
	fonts := []string{"Helvetica", "Helvetica-Bold", "Helvetica-Oblique"}
	var gs strings.Builder
	for i, k := range names {
		fmt.Fprintf(&gs, "/%s %d 0 R ", c.alphas[k], 5+len(fonts)+i)
	}
	obj("<< /Type /Catalog /Pages 2 0 R >>")
	obj("<< /Type /Pages /Kids [3 0 R] /Count 1 >>")
	obj(fmt.Sprintf("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %s %s] /Contents 4 0 R /Resources << /Font << /F1 5 0 R /F2 6 0 R /F3 7 0 R >> /ExtGState << %s>> >> >>", f2(c.w), f2(h), gs.String()))
	offs = append(offs, out.Len())
	fmt.Fprintf(&out, "4 0 obj\n<< /Length %d >>\nstream\n", len(head)+len(body))
	out.Write(head)
	out.Write(body)
	out.WriteString("\nendstream\nendobj\n")
	for _, f := range fonts {
		obj("<< /Type /Font /Subtype /Type1 /BaseFont /" + f + " /Encoding /WinAnsiEncoding >>")
	}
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

// ------------------------------------------------------------ text widths

// Helvetica advance widths (1/1000 em) for ASCII 32..126.
var helvW = [95]uint16{278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278,
	556, 556, 556, 556, 556, 556, 556, 556, 556, 556,
	278, 278, 584, 584, 584, 556, 1015,
	667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611,
	278, 278, 278, 469, 556, 333,
	556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500,
	334, 260, 334, 584}

func textWidth(s string, size float64, face byte) float64 {
	var w float64
	for _, r := range s {
		switch {
		case r >= 32 && r < 127:
			w += float64(helvW[r-32])
		case r == '×', r == '−':
			w += 584
		case r == '·':
			w += 278
		case r == '–':
			w += 556
		case r < 0x2E80:
			w += 600
		default:
			w += 1000 // CJK / full width
		}
	}
	if face == fBold {
		w *= 1.06
	}
	return w * size / 1000
}
