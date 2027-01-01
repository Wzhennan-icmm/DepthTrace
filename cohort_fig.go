package main

// Pictures of a cohort: the interactive page (web/cohort.html with the data
// put in) and a static heat map.

import (
	_ "embed"
	"encoding/base64"
	"encoding/binary"
	"encoding/json"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"strconv"
	"strings"
)

//go:embed web/cohort.html
var cohortPage string

// maxPageCells bounds the size of the page (about 11 bytes per cell).
const maxPageCells = 4_000_000

func (j *cohortJob) writeHTML(path string) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	hw := newHashWriter(f)
	setDigest(path, hw)
	err = j.page(hw)
	if e := f.Close(); err == nil {
		err = e
	}
	return err
}

func (j *cohortJob) page(w io.Writer) error {
	n := len(j.samples) * len(j.targets)
	if n > maxPageCells {
		fmt.Fprintf(os.Stderr, "提示: %d 个样本 × %d 个靶区太多，cohort.html 只放低覆盖最频繁的靶区（完整结果见各 .tsv）\n", len(j.samples), len(j.targets))
	}
	idx := make([]int, len(j.targets))
	for i := range idx {
		idx[i] = i
	}
	if n > maxPageCells {
		idx = topBy(len(idx), max(1, maxPageCells/len(j.samples)), func(i int) int64 { return int64(j.targets[i].low) })
	}
	type page struct {
		T       int      `json:"T"`
		F       float64  `json:"F"`
		Rule    string   `json:"rule"`
		Lang    string   `json:"lang"`
		Samples [][3]any `json:"samples"` // name, batch, path
		Targets [][5]any `json:"targets"` // name, chrom, start, end, genes
		Mean    string   `json:"mean"`    // float32, samples x targets
		Reach   string   `json:"reach"`   // uint32: bases that reach T; 0xffffffff: NA
	}
	p := page{T: j.thr[0], F: j.minFrac, Rule: policyText(j.rule, j.fig.lang), Lang: j.fig.lang}
	mean, reach := make([]byte, 0, 4*len(idx)*len(j.samples)), make([]byte, 0, 4*len(idx)*len(j.samples))
	for _, s := range j.samples {
		p.Samples = append(p.Samples, [3]any{s.Name, s.Batch, s.Path})
		for _, i := range idx {
			m, r := float32(math.NaN()), uint32(math.MaxUint32)
			if !s.na[i] {
				m, r = float32(j.meanOf(s, i)), s.reach[0][i]
			}
			mean = binary.LittleEndian.AppendUint32(mean, math.Float32bits(m))
			reach = binary.LittleEndian.AppendUint32(reach, r)
		}
	}
	for _, i := range idx {
		t := j.targets[i]
		p.Targets = append(p.Targets, [5]any{t.Name, t.Chrom, t.Start, t.End, t.Genes})
	}
	p.Mean, p.Reach = base64.StdEncoding.EncodeToString(mean), base64.StdEncoding.EncodeToString(reach)
	data, err := json.Marshal(p) // escapes < and >, so names cannot end the script element
	if err != nil {
		return err
	}
	a, b, ok := strings.Cut(cohortPage, "/*DATA*/")
	if !ok {
		return fmt.Errorf("cohort.html 模板缺少数据位置")
	}
	for _, x := range [][]byte{[]byte(a), data, []byte(b)} {
		if _, err := w.Write(x); err != nil {
			return err
		}
	}
	return nil
}

type cohortLabels struct{ title, freq, low, enough, na, nlow, agg, target, batch string }

var cohortText = map[string]cohortLabels{
	"zh": {"各靶区深度 ≥%d× 的碱基比例", "低覆盖样本的比例", "低覆盖（不足 %s%%）", "达标", "NA：缺少参考序列", "低覆盖靶区", "每列合并 %d 个靶区，取最低值", "靶区（%d 个，按给定顺序）", "批次"},
	"en": {"Bases with depth ≥%d× in each target", "Samples with low coverage", "low (less than %s%%)", "sufficient", "NA: reference missing", "low targets", "each column joins %d targets, lowest value", "Targets (%d, in the given order)", "batch"},
}

// figures draws the static heat map: samples (by batch, then by rank) in
// rows, targets in the given order in columns, the low frequency of every
// target on top and the number of low targets of every sample at the right.
func (j *cohortJob) figures(dir string) ([]string, error) {
	var out []string
	for _, ext := range j.fig.list() {
		p := filepath.Join(dir, "heatmap."+ext)
		if err := os.WriteFile(p, j.renderHeat(ext), 0o644); err != nil {
			return nil, err
		}
		out = append(out, p)
	}
	return out, nil
}

func (j *cohortJob) renderHeat(format string) []byte {
	rows := make([]int, 0, len(j.samples))
	for _, b := range j.batches {
		for r := 1; r <= len(j.samples); r++ {
			for k, s := range j.samples {
				if s.rank == r && s.Batch == b {
					rows = append(rows, k)
				}
			}
		}
	}
	const nameMax, batchMax, rightW = 150.0, 90.0, 96.0
	batches := len(j.batches) > 1
	batchW := 0.0
	if batches {
		for _, b := range j.batches {
			batchW = math.Max(batchW, math.Min(textWidth(b, fzText, fBold), batchMax)+18)
		}
	}
	X0 := 46.0
	for _, s := range j.samples {
		X0 = math.Max(X0, math.Min(textWidth(s.Name, fzText, fRegular), nameMax)+18+batchW)
	}
	X1 := float64(j.fig.width) - rightW
	nt := len(j.targets)
	K := max(1, int(math.Ceil(float64(nt)/(X1-X0))))
	nc := (nt + K - 1) / K
	cw := math.Min((X1-X0)/float64(nc), 34)
	X1 = X0 + cw*float64(nc)
	// few targets need less room
	p := newPage(format, j.fig.theme, j.fig.lang, math.Min(float64(j.fig.width), math.Max(X1+rightW, 640)))
	p.letters = j.fig.letters
	p.X0, p.X1 = X0, p.W-8
	cv, th := p.cv, p.th
	tx := cohortText[p.lang]
	rh := 17.0
	switch {
	case len(rows) > 120:
		rh = 6
	case len(rows) > 60:
		rh = 11
	}
	T := j.thr[0]
	limit := strconv.FormatFloat(100*j.minFrac, 'f', -1, 64)
	p.titleLine(fmt.Sprintf(tx.title, T), fmt.Sprintf(p.tr("%d 个样本 × %d 个靶区", "%d samples × %d targets"), len(rows), nt))

	// --- how often every target is low
	const hFreq = 40.0
	cv.open("frequency")
	hy := p.head()
	p.headText(X0, hy, tx.freq, "")
	y0 := p.y
	for _, v := range []float64{0, 0.5, 1} {
		y := math.Round(y0+hFreq*(1-v)) + 0.5
		col := th.grid
		if v == 0 {
			col = th.axis
		}
		cv.hline(X0, X1, y, col, 1, false)
		cv.text(X0-7, y, fmt.Sprintf("%.0f%%", 100*v), fzTick, fRegular, th.ink2, 'r', 'm')
	}
	gap := 0.0
	if cw > 4 {
		gap = 1
	}
	box := func(p []pathOp, x, y, w, h float64) []pathOp {
		return append(p, pathOp{'M', x, y}, pathOp{'L', x + w, y}, pathOp{'L', x + w, y + h}, pathOp{'L', x, y + h}, pathOp{op: 'Z'})
	}
	dark := th.short[3]
	bw := math.Min(cw-gap, 24)
	var bars []pathOp
	for c := 0; c < nc; c++ {
		f := 0.0
		for i := c * K; i < min(nt, (c+1)*K); i++ {
			f = math.Max(f, j.targets[i].freq())
		}
		if f > 0 {
			bars = box(bars, X0+cw*float64(c)+(cw-gap-bw)/2, y0+hFreq*(1-f), math.Max(bw, 0.75), hFreq*f)
		}
	}
	cv.path(bars, dark, 1, "", 0, 0)
	cv.close()
	p.y += hFreq + 12

	// --- the matrix: what is missing below the limit is shaded, the rest is
	// one pale colour
	shade := func(f float64) string { return heatColorG(th.short, 1-math.Round(f/j.minFrac*20)/20) }
	cells := map[string][]pathOp{}
	var order []string
	put := func(col string, x, y, w, h float64) {
		if cells[col] == nil {
			order = append(order, col)
		}
		cells[col] = box(cells[col], x, y, w, h)
	}
	var nas []pathOp
	maxLow := 1
	for _, s := range j.samples {
		maxLow = max(maxLow, s.low)
	}
	cv.open("matrix")
	cv.text(X1+12, p.y-9, tx.nlow, fzNote, fRegular, th.ink2, 'l', 'm')
	yMap, last := p.y, ""
	y := yMap
	for r, k := range rows {
		s := j.samples[k]
		if r > 0 && s.Batch != last {
			y += 5
		}
		if rh > 10 {
			cv.text(X0-8, y+rh/2, clipText(s.Name, fzTick, fRegular, nameMax), fzTick, fRegular, th.ink, 'r', 'm')
		}
		if batches && (r == 0 || s.Batch != last) {
			b := s.Batch
			if b == "" {
				b = "-"
			}
			cv.text(8, y+math.Max(rh, 11)/2, clipText(b, fzText, fBold, batchMax), fzText, fBold, th.ink, 'l', 'm')
		}
		last = s.Batch
		h := rh - 1
		if rh <= 6 {
			h = rh
		}
		for c := 0; c < nc; c++ {
			v, low := math.NaN(), false
			for i := c * K; i < min(nt, (c+1)*K); i++ {
				if s.na[i] {
					continue
				}
				if f := float64(s.reach[0][i]) / float64(j.targets[i].length()); !(v <= f) {
					v = f
				}
				low = low || j.low(s, i)
			}
			x, w := X0+cw*float64(c), math.Max(cw-gap, 0.75)
			switch {
			case math.IsNaN(v):
				put(th.na, x, y, w, h)
				if cw > 6 && rh > 10 { // NA is marked, not only shaded
					nas = append(nas, pathOp{'M', x + w/2 - 3, y + h/2 + 3}, pathOp{'L', x + w/2 + 3, y + h/2 - 3})
				}
			case low:
				put(shade(v), x, y, w, h)
			default:
				put(th.enough, x, y, w, h)
			}
		}
		if s.low > 0 {
			cv.round(X1+12, y+(h-math.Min(h, 9))/2, math.Max(44*float64(s.low)/float64(maxLow), 1), math.Min(h, 9), 1.5, dark, 1)
		}
		if rh > 10 {
			cv.text(X1+16+44*float64(s.low)/float64(maxLow), y+rh/2-0.5, fmt.Sprint(s.low), fzTick, fRegular, th.ink2, 'l', 'm')
		}
		y += rh
	}
	for _, col := range order {
		cv.path(cells[col], col, 1, "", 0, 0)
	}
	cv.path(nas, "", 0, th.ink2, 1, 1)
	// the names of the targets, if there is room
	if K == 1 && cw >= 12 {
		w := 0.0
		for _, t := range j.targets {
			w = math.Max(w, textWidth(t.Name, 9.5, fRegular))
		}
		if w = math.Min(w, 90); w > 0 {
			for i, t := range j.targets {
				s := clipText(t.Name, 9.5, fRegular, 90)
				cv.vtext(X0+cw*(float64(i)+0.5)-gap/2, y+6+textWidth(s, 9.5, fRegular)/2, s, 9.5, th.ink2)
			}
			y += w + 8
		}
	}
	y += 6
	s := fmt.Sprintf(tx.target, nt)
	if K > 1 {
		s += " · " + fmt.Sprintf(tx.agg, K)
	}
	cv.text((X0+X1)/2, y, s, fzText, fRegular, th.ink2, 'c', 't')
	cv.close()
	p.y = y + 30

	// --- legend
	cv.open("legend")
	y = p.y
	cv.text(X0, y, "0%", fzTick, fRegular, th.ink2, 'l', 'm')
	x := X0 + textWidth("0%", fzTick, fRegular) + 5
	rev := make([]string, len(th.short))
	for i, c := range th.short {
		rev[len(rev)-1-i] = c
	}
	x = p.ramp(x, y, 96, rev) + 5
	cv.text(x, y, limit+"%", fzTick, fRegular, th.ink2, 'l', 'm')
	x = p.keyText(x+textWidth(limit+"%", fzTick, fRegular)+8, y, fmt.Sprintf(tx.low, limit))
	x = p.keyBox(x, y, th.enough, 1, tx.enough)
	p.keyBox(x, y, th.na, 1, tx.na)
	cv.close()
	p.y = y + 12
	p.caption(policyText(j.rule, p.lang) + " · " + appName + " " + version)
	return p.finish()
}
