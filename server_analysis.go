package main

// Viewer side of the newer analyses: threshold intervals and the static
// figure of the policy comparison, the rule scan, the comparison of two
// open files and the cohort page. They call the same code as the command
// line and hand out the command that writes the complete files.

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"net/http"
	"net/url"
	"os"
	"path/filepath"
	"strings"
	"time"
)

func (s *server) analysisRoutes(api func(string, func(http.ResponseWriter, *http.Request) (any, error))) {
	api("/api/sensitivity", s.apiSensitivity)
	api("/api/flips", s.apiFlips)
	api("/api/cmpfigure", s.apiCmpFigure)
	api("/api/scan", s.apiScan)
	api("/api/bamdiff", s.apiBamdiff)
	api("/api/cohort", s.apiCohort)
	api("/api/cohortpage", s.apiCohortPage)
}

// apiSensitivity derives rule B of a sensitivity analysis from rule A, with
// the function the command line uses.
func (s *server) apiSensitivity(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		Filter Filter `json:"filter"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	req.Filter.normalize()
	b, info, err := sensitivityPolicy(PolicyOf(req.Filter, "A"))
	if err != nil {
		return nil, err
	}
	f, err := b.Filter()
	if err != nil {
		return nil, err
	}
	return map[string]any{"filterB": f, "info": info, "policyB": b}, nil
}

// cmpSelection resolves the file and region of a comparison request.
func (s *server) cmpSelection(req *cmpReq) (*BamFile, Region, error) {
	f0, rg, files, err := s.cmpPrepare(req)
	if err != nil {
		return nil, Region{}, err
	}
	frg, ok := regionFor(f0, files[0], rg)
	if !ok {
		return nil, Region{}, errors.New("该文件中没有对应的染色体")
	}
	return files[0], frg, nil
}

// cmpRequest reads a comparison request from ?q= or the body.
func cmpRequest(r *http.Request, req any) error {
	if q := r.URL.Query().Get("q"); q != "" {
		if err := json.Unmarshal([]byte(q), req); err != nil {
			return fmt.Errorf("参数错误: %v", err)
		}
		return nil
	}
	return decode(r, req)
}

type flipReq struct {
	cmpReq
	States string `json:"states"`
	Gene   string `json:"gene"`
	Feat   string `json:"feature"`
	MinLen int64  `json:"minLen"`
	Merge  int64  `json:"merge"`
}

type flipOut struct {
	Start int64   `json:"start"`
	End   int64   `json:"end"`
	State string  `json:"state"`
	Bases int64   `json:"bases"`
	MeanA float64 `json:"meanA"`
	MeanB float64 `json:"meanB"`
	MinA  uint32  `json:"minA"`
	MinB  uint32  `json:"minB"`
	Genes string  `json:"genes"`
	Why   string  `json:"why"`
}

// apiFlips lists the threshold intervals of the view: by state, inside a
// gene, by size; or, with download=1, all of them as BED.
func (s *server) apiFlips(w http.ResponseWriter, r *http.Request) (any, error) {
	var req flipReq
	if err := cmpRequest(r, &req); err != nil {
		return nil, err
	}
	bf, rg, err := s.cmpSelection(&req.cmpReq)
	if err != nil {
		return nil, err
	}
	an := s.getAnnot()
	q := flipQuery{T: req.Thresholds[0], MinLen: req.MinLen, Merge: req.Merge, Why: true}
	if q.States, err = parseStates(req.States); err != nil {
		return nil, err
	}
	regions := []Region{rg}
	if strings.TrimSpace(req.Gene) != "" {
		if an == nil {
			return nil, errors.New("按基因筛选需要先加载基因注释")
		}
		sel, err := geneRegions(bf, an, req.Gene, req.Feat)
		if err != nil {
			return nil, err
		}
		if regions = intersectRegions(sel, regions); len(regions) == 0 {
			return nil, errors.New("该基因不在当前视图内")
		}
	}
	t0 := time.Now()
	rows, o, err := listFlips(r.Context(), bf, regions, req.Filter, req.FilterB, q, an, s.nthreads(), nil)
	if err != nil {
		return nil, err
	}
	chrom := bf.Refs[rg.Tid].Name
	if r.URL.Query().Get("download") == "1" {
		name := exportBase(fmt.Sprintf("threshold_%d_%s_%d_%d", q.T, chrom, rg.Start+1, rg.End)) + ".bed"
		w.Header().Set("Content-Type", "text/plain; charset=utf-8")
		w.Header().Set("Content-Disposition", "attachment; filename*=UTF-8''"+url.PathEscape(name))
		fmt.Fprintf(w, "track name=\"threshold %dx\" description=\"%s: %s:%d-%d (0-based, half-open)\" itemRgb=\"On\"\n", q.T, toolName, chrom, rg.Start+1, rg.End)
		pa, pb := PolicyOf(req.Filter, ""), PolicyOf(req.FilterB, "")
		fmt.Fprintf(w, "# A: %s\n# B: %s\n%s\tstate_bases\tid\tgenes\treasons\n", pa.String(), pb.String(), flipCols)
		var b []byte
		for i := range rows {
			g := rows[i].Genes
			if g == "" {
				g = "-"
			}
			b = appendFlipRow(b[:0], chrom, &rows[i].flipRun)
			w.Write(fmt.Appendf(b, "\t%d\t%d\t%s\t%s\n", rows[i].Bases, i+1, g, rows[i].Why))
		}
		return nil, errStreamed
	}
	res := struct {
		T      int       `json:"T"`
		Chrom  string    `json:"chrom"`
		Start  int64     `json:"start"`
		End    int64     `json:"end"`
		Rows   []flipOut `json:"rows"`
		N      [4]int    `json:"n"`
		Bases  [4]int64  `json:"bases"`
		Total  int       `json:"total"`
		Length int64     `json:"length"`
		Ms     float64   `json:"ms"`
	}{T: q.T, Chrom: chrom, Start: rg.Start, End: rg.End, Rows: []flipOut{}, Total: len(rows), Length: o.Union.Length}
	limit := req.Limit
	if limit <= 0 || limit > 5000 {
		limit = 500
	}
	for i := range rows {
		x := &rows[i]
		res.N[x.State]++
		res.Bases[x.State] += x.Bases
		if len(res.Rows) < limit {
			L := float64(x.End - x.Start)
			res.Rows = append(res.Rows, flipOut{x.Start, x.End, flipNames[x.State], x.Bases, round2(float64(x.SumA) / L), round2(float64(x.SumB) / L), x.MinA, x.MinB, x.Genes, x.Why})
		}
	}
	res.Ms = float64(time.Since(t0).Microseconds()) / 1000
	return res, nil
}

// figStyle takes the look of a figure from the request.
type figStyle struct {
	Theme string `json:"theme"`
	Lang  string `json:"lang"`
	Width int    `json:"width"`
}

func (f figStyle) args(format string) (figArgs, error) {
	a := figArgs{formats: format, theme: f.Theme, lang: f.Lang, width: min(f.Width, 4000), max: 1}
	return a, a.check()
}

// apiCmpFigure draws the comparison figure of the selection: svg or pdf, or
// the numbers behind it (tsv).
func (s *server) apiCmpFigure(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		cmpReq
		figStyle
	}
	if err := cmpRequest(r, &req); err != nil {
		return nil, err
	}
	bf, rg, err := s.cmpSelection(&req.cmpReq)
	if err != nil {
		return nil, err
	}
	format := r.URL.Query().Get("format")
	kind := map[string]string{"svg": "image/svg+xml", "pdf": "application/pdf", "tsv": "text/tab-separated-values; charset=utf-8"}[format]
	if kind == "" {
		return nil, errors.New("format 只能是 svg、pdf 或 tsv")
	}
	draw := format
	if draw == "tsv" {
		draw = "svg"
	}
	fig, err := req.args(draw)
	if err != nil {
		return nil, err
	}
	an := s.getAnnot()
	d, err := computeCompareFigure(r.Context(), bf, rg, req.Filter, req.FilterB, req.Thresholds, an, 0, fig.width, s.nthreads(), nil)
	if err != nil {
		return nil, err
	}
	name := exportBase(fmt.Sprintf("compare_%s_%d_%d", d.chrom, rg.Start+1, rg.End)) + "." + format
	var data []byte
	if format == "tsv" {
		tmp, err := os.CreateTemp("", toolName+"-fig-")
		if err != nil {
			return nil, err
		}
		tmp.Close()
		defer os.Remove(tmp.Name())
		if err := writeFigTable(tmp.Name(), d); err != nil {
			return nil, err
		}
		takeDigest(tmp.Name())
		if data, err = os.ReadFile(tmp.Name()); err != nil {
			return nil, err
		}
	} else {
		lang := fig.lang
		if format == "pdf" {
			lang = "en"
		}
		data = renderCompareFigure(d, an, PolicyOf(req.Filter, ""), PolicyOf(req.FilterB, ""), &fig, compareCaption(d, lang), format)
	}
	w.Header().Set("Content-Type", kind)
	w.Header().Set("Content-Disposition", "attachment; filename*=UTF-8''"+url.PathEscape(name))
	w.Write(data)
	return nil, errStreamed
}

func thrList(t []int) string { return strings.Trim(strings.ReplaceAll(fmt.Sprint(t), " ", ","), "[]") }

// apiScan runs a rule scan on the view: the rule of the toolbar is the base,
// rules are given as text ("name:rule") and as single changes of the base.
func (s *server) apiScan(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		cmpReq
		figStyle
		Rules []string `json:"rules"`
		Vary  []string `json:"vary"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	bf, rg, err := s.cmpSelection(&req.cmpReq)
	if err != nil {
		return nil, err
	}
	base, err := newRule("当前过滤条件", PolicyOf(req.Filter, ""))
	if err != nil {
		return nil, err
	}
	j := &scanJob{bf: bf, shown: bf.Path, rules: []namedRule{base}, thr: req.Thresholds, regions: []Region{rg}, annot: s.getAnnot(), gzip: "no"}
	if j.fig, err = req.args("svg"); err != nil {
		return nil, err
	}
	args := []string{toolName, "scan", "-i", shellQuote(absPath(bf.Path)), "-R", shellQuote(fmt.Sprintf("%s:%d-%d", bf.Refs[rg.Tid].Name, rg.Start+1, rg.End)),
		"-T", thrList(j.thr), "-P", shellQuote(base.Name + ":" + policySpec(base.P))}
	for _, x := range req.Rules {
		if strings.TrimSpace(x) == "" {
			continue
		}
		args = append(args, "-P", shellQuote(strings.TrimSpace(x)))
		one, err := parseRule(x)
		if err != nil {
			return nil, fmt.Errorf("规则 %q: %w", x, err)
		}
		if j.rules, err = addRules(j.rules, []namedRule{one}); err != nil {
			return nil, err
		}
	}
	for _, v := range req.Vary {
		if strings.TrimSpace(v) == "" {
			continue
		}
		args = append(args, "-vary", shellQuote(strings.TrimSpace(v)))
		more, err := varyRules(base, v)
		if err != nil {
			return nil, err
		}
		if j.rules, err = addRules(j.rules, more); err != nil {
			return nil, err
		}
	}
	if len(j.rules) < 2 || len(j.rules) > maxRules {
		return nil, fmt.Errorf("需要至少一条与当前过滤条件不同的规则（最多 %d 条）", maxRules-1)
	}
	job := s.newJob("scan", "analysis", func(ctx context.Context, jb *Job) (any, error) {
		jb.stage.Store("多规则扫描")
		t0 := time.Now()
		iv := &cmpInterval{ID: 1, Tid: rg.Tid, Start: rg.Start, End: rg.End}
		res := &scanResult{union: rg.End - rg.Start, ivs: []*scanIv{newScanIv(iv, len(j.rules), len(j.thr))}, hist: make([]map[uint64]int64, len(j.thr))}
		for k := range res.hist {
			res.hist[k] = map[uint64]int64{}
		}
		fs := make([]Filter, len(j.rules))
		for i, x := range j.rules {
			fs[i] = x.F
		}
		var err error
		res.counts, err = multiDepth(ctx, []depthSource{{bf: bf, fs: fs}}, j.regions, s.nthreads(), &jb.prog, j.work(newIntervalIndex([]*cmpInterval{iv}), false), func(v any) error {
			p := v.(*scanPart)
			for _, x := range p.ivs {
				res.ivs[0].add(x)
			}
			for k, h := range p.hist {
				for m, n := range h {
					res.hist[k][m] += n
				}
			}
			return nil
		})
		if err != nil {
			return nil, err
		}
		jb.stage.Store("画图")
		f, err := j.computeFigure(ctx, rg, s.nthreads())
		if err != nil {
			return nil, err
		}
		type row struct {
			Name   string  `json:"name"`
			Diff   string  `json:"diff"`
			Rule   string  `json:"rule"`
			Reads  uint64  `json:"reads"`
			Mean   float64 `json:"mean"`
			Reach  int64   `json:"reach"`
			Below  int64   `json:"below"`
			Above  int64   `json:"above"`
			Only   int64   `json:"only"`
			IsBase bool    `json:"base"`
		}
		var rows []row
		x := res.ivs[0]
		for i, rl := range j.rules {
			q := row{Name: rl.Name, Rule: rl.P.String(), Diff: ruleDiff(base.P, rl.P), Reads: res.counts[i].Reads, Mean: round2(float64(x.sum[i]) / float64(res.union)), Reach: x.reach[0][i], IsBase: i == j.base}
			for m, n := range res.hist[0] {
				ch := j.changed(m)
				if ch>>i&1 == 0 {
					continue
				}
				if m>>j.base&1 != 0 {
					q.Below += n
				} else {
					q.Above += n
				}
				if ch == 1<<i {
					q.Only += n
				}
			}
			rows = append(rows, q)
		}
		return map[string]any{"kind": "scan", "svg": string(j.renderFigure(f, f.caption(j.fig.lang), "svg")), "rules": rows, "T": j.thr[0], "length": res.union,
			"all": x.all[0], "none": x.none[0], "depends": res.union - x.all[0] - x.none[0], "file": displayName(bf),
			"command": strings.Join(append(args, "-fig", "svg", "-o", "scan"), " "), "ms": float64(time.Since(t0).Microseconds()) / 1000}, nil
	})
	return map[string]string{"job": job.ID}, nil
}

func absPath(p string) string {
	if a, err := filepath.Abs(p); err == nil {
		return a
	}
	return p
}

// apiBamdiff compares two open files on the view.
func (s *server) apiBamdiff(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		cmpReq
		figStyle
		File2  string `json:"file2"`
		Search string `json:"search"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	bf, rg, err := s.cmpSelection(&req.cmpReq)
	if err != nil {
		return nil, err
	}
	b2, err := s.file(req.File2)
	if err != nil {
		return nil, err
	}
	if b2 == bf {
		return nil, errors.New("请选择两个不同的文件")
	}
	if b2.index() == nil {
		return nil, fmt.Errorf("%s 没有索引，请先点击“建立索引”", b2.Name)
	}
	if req.Search != "file" {
		req.Search = "region"
	}
	fig, err := req.args("svg")
	if err != nil {
		return nil, err
	}
	p := PolicyOf(req.Filter, "")
	j := &bamdiffJob{bf: [2]*BamFile{bf, b2}, shown: [2]string{bf.Path, b2.Path}, rule: [2]Policy{p, p}, f: [2]Filter{req.Filter, req.Filter}, thr: req.Thresholds,
		regions: []Region{rg}, search: req.Search, gzip: "no", fig: fig, annot: s.getAnnot()}
	if err := j.checkReferences(); err != nil {
		return nil, err
	}
	job := s.newJob("bamdiff", "analysis", func(ctx context.Context, jb *Job) (any, error) {
		jb.stage.Store("比较两个 BAM")
		t0 := time.Now()
		dir, err := os.MkdirTemp("", toolName+"-bamdiff-")
		if err != nil {
			return nil, err
		}
		defer os.RemoveAll(dir)
		o, sum, tot, outputs, err := j.run(ctx, dir, s.nthreads())
		if err != nil {
			return nil, err
		}
		for _, p := range outputs {
			takeDigest(p)
		}
		files, err := j.figures(ctx, o, sum, dir, s.nthreads())
		if err != nil {
			return nil, err
		}
		svg, err := os.ReadFile(files[0])
		if err != nil {
			return nil, err
		}
		for _, p := range files {
			takeDigest(p)
		}
		type class struct {
			Name    string `json:"name"`
			Zh      string `json:"zh"`
			Records int64  `json:"records"`
			B1      int64  `json:"b1"`
			B2      int64  `json:"b2"`
		}
		var cl []class
		for c, t := range tot {
			if t.recs > 0 {
				cl = append(cl, class{diffNames[c], diffZh[c], t.recs, t.bases[0], t.bases[1]})
			}
		}
		head, rows, err := tsvHead(filepath.Join(dir, "reads.tsv"), 300)
		if err != nil {
			return nil, err
		}
		cmd := []string{toolName, "bamdiff", "-1", shellQuote(absPath(bf.Path)), "-2", shellQuote(absPath(b2.Path)), "-R", fmt.Sprintf("%s:%d-%d", bf.Refs[rg.Tid].Name, rg.Start+1, rg.End),
			"-A", shellQuote(policySpec(p)), "-T", thrList(j.thr), "-search", req.Search, "-fig", "svg", "-o", "bamdiff"}
		return map[string]any{"kind": "bamdiff", "svg": string(svg), "classes": cl, "header": head, "rows": rows, "total": len(sum.rows), "same": sum.same, "notes": j.notes,
			"sum1": o.Union.SumA, "sum2": o.Union.SumB, "lost": o.Union.Lost[0], "gained": o.Union.Gained[0], "T": j.thr[0], "length": o.Union.Length,
			"name1": displayName(bf), "name2": displayName(b2), "command": strings.Join(cmd, " "), "ms": float64(time.Since(t0).Microseconds()) / 1000}, nil
	})
	return map[string]string{"job": job.ID}, nil
}

// tsvHead reads the header and the first rows of a table.
func tsvHead(path string, limit int) (head []string, rows [][]string, err error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, nil, err
	}
	rows = [][]string{}
	for _, l := range strings.Split(string(data), "\n") {
		switch {
		case l == "" || strings.HasPrefix(l, "# "):
		case l[0] == '#':
			head = strings.Split(l[1:], "\t")
		case len(rows) < limit:
			rows = append(rows, strings.Split(l, "\t"))
		}
	}
	return head, rows, nil
}

// apiCohort computes the target matrix of the open files and keeps the page
// for apiCohortPage.
func (s *server) apiCohort(w http.ResponseWriter, r *http.Request) (any, error) {
	var req struct {
		cmpReq
		Bed     string            `json:"bed"`
		Genes   string            `json:"genes"`
		Feat    string            `json:"feature"`
		F       float64           `json:"F"`
		Batches map[string]string `json:"batches"` // by file ID
		Theme   string            `json:"theme"`
	}
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	req.Filter.normalize()
	if len(req.Files) == 0 {
		return nil, errors.New("没有打开的文件")
	}
	j := &cohortJob{rule: PolicyOf(req.Filter, ""), annot: s.getAnnot(), html: true, bedPath: req.Bed, fig: figArgs{lang: "zh"}}
	if err := j.setRule(req.F, thrList(req.Thresholds)); err != nil {
		return nil, err
	}
	for _, id := range req.Files {
		bf, err := s.file(id)
		if err != nil {
			return nil, err
		}
		j.samples = append(j.samples, &cohortSample{Path: bf.Path, Name: displayName(bf), Batch: strings.TrimSpace(req.Batches[id])})
	}
	if req.Bed != "" {
		ts, err := readTargets(req.Bed)
		if err != nil {
			return nil, err
		}
		j.targets = append(j.targets, ts...)
	}
	if strings.TrimSpace(req.Genes) != "" {
		ts, err := j.resolve(nil, req.Genes, req.Feat)
		if err != nil {
			return nil, err
		}
		j.targets = append(j.targets, ts...)
	}
	if len(j.targets) == 0 {
		return nil, errors.New("请给出靶区 BED 文件，或基因名（需要已加载注释）")
	}
	job := s.newJob("cohort", "analysis", func(ctx context.Context, jb *Job) (any, error) {
		jb.prog.setTotal(int64(len(j.samples)))
		files := j.openAll()
		defer files.stop()
		for i, x := range j.samples {
			jb.stage.Store(fmt.Sprintf("样本 %d/%d：%s", i+1, len(j.samples), x.Name))
			if err := j.compute(ctx, files, i, s.nthreads()); err != nil {
				return nil, fmt.Errorf("%s: %w", x.Name, err)
			}
			jb.prog.add(1)
		}
		j.sameReference()
		if j.annot != nil {
			for _, t := range j.targets {
				t.Genes = geneNames(j.annot, t.Chrom, t.Start, t.End)
			}
		}
		j.summarize()
		var page bytes.Buffer
		if err := j.page(&page); err != nil {
			return nil, err
		}
		id := randHex(8)
		s.mu.Lock()
		if s.pages == nil || len(s.pages) >= 8 {
			s.pages = map[string][]byte{}
		}
		s.pages[id] = page.Bytes()
		s.mu.Unlock()
		var notes []string
		for _, x := range j.samples {
			if x.Note != "" {
				notes = append(notes, x.Name+": "+x.Note)
			}
		}
		return map[string]any{"kind": "cohort", "url": "/api/cohortpage?id=" + id, "samples": len(j.samples), "targets": len(j.targets), "low": len(j.recurrent()), "notes": notes}, nil
	})
	return map[string]string{"job": job.ID}, nil
}

func (s *server) apiCohortPage(w http.ResponseWriter, r *http.Request) (any, error) {
	s.mu.Lock()
	page := s.pages[r.URL.Query().Get("id")]
	s.mu.Unlock()
	if page == nil {
		return nil, errors.New("页面已过期，请重新计算")
	}
	w.Header().Set("Content-Type", "text/html; charset=utf-8")
	w.Header().Set("Cache-Control", "no-store")
	io.Copy(w, bytes.NewReader(page))
	return nil, errStreamed
}
