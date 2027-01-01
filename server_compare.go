package main

// Viewer side of the policy comparison: /api/compare draws A, B and the
// difference for every sample of the view, /api/evidence lists the records
// behind the difference in a selected range (preview with denominator, or
// the complete table as a download) and /api/cmpmanifest gives a manifest
// with the command line that recomputes the selection.

import (
	"archive/zip"
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"math"
	"net/http"
	"net/url"
	"os"
	"path/filepath"
	"strings"
	"time"
)

type cmpReq struct {
	viewReq
	FilterB    Filter `json:"filterB"`
	Thresholds []int  `json:"thresholds"`
	Sens       bool   `json:"sens"`  // B was derived from A by /api/sensitivity
	File       string `json:"file"`  // evidence: one file
	Limit      int    `json:"limit"` // evidence preview rows
}

type reasonRow struct {
	Kind    string `json:"kind"`
	Reasons string `json:"reasons"`
	Records int64  `json:"records"`
	Bases   int64  `json:"bases"`
	Plus    int64  `json:"plus"`
	Minus   int64  `json:"minus"`
}

type cmpSummary struct {
	ID         string      `json:"id"`
	Name       string      `json:"name"`
	Length     int64       `json:"length"`
	SumA       uint64      `json:"sumA"`
	SumB       uint64      `json:"sumB"`
	AOnly      int64       `json:"aOnly"`
	BOnly      int64       `json:"bOnly"`
	Cnt        int64       `json:"cnt"`   // counting part, net read-bases
	CntBy      [4]int64    `json:"cntBy"` // by cause: deletions, base quality, mate overlap, mate transfer
	Thresholds []int       `json:"thresholds"`
	Lost       []int64     `json:"lost"`
	Gained     []int64     `json:"gained"`
	Reasons    []reasonRow `json:"reasons"`
	StatsA     RegionStats `json:"statsA"`
	StatsB     RegionStats `json:"statsB"`
	Undet      [2][3]int64 `json:"undet"` // A, B: identity unknown, MAPQ 255, no base qualities
	Error      string      `json:"error,omitempty"`
	NoChrom    bool        `json:"noChrom,omitempty"`
	// sensitivity analysis: positions where B > A (there should be none) and
	// the first of them
	Checked   bool  `json:"checked,omitempty"`
	Exceed    int64 `json:"exceed,omitempty"`
	ExceedPos int64 `json:"exceedPos,omitempty"` // 1-based
	ExceedA   int32 `json:"exceedA,omitempty"`
	ExceedB   int32 `json:"exceedB,omitempty"`
}

// sensitivityOf checks that rule B is the one derived from rule A.
func (req *cmpReq) sensitivityOf() *sensitivityInfo {
	if !req.Sens {
		return nil
	}
	b, info, err := sensitivityPolicy(PolicyOf(req.Filter, "A"))
	if err != nil {
		return nil
	}
	if f, err := b.Filter(); err != nil || f != req.FilterB {
		return nil
	}
	return &info
}

type cmpResult struct {
	depthResult
	PolicyA string       `json:"policyA"`
	PolicyB string       `json:"policyB"`
	Compare []cmpSummary `json:"compare"`
}

func (s *server) cmpPrepare(req *cmpReq) (*BamFile, Region, []*BamFile, error) {
	req.FilterB.normalize()
	f0, regs, err := s.resolveView(&req.viewReq)
	if err != nil {
		return nil, Region{}, nil, err
	}
	if req.Mode == "genome" || len(regs) != 1 {
		return nil, Region{}, nil, errors.New("规则对比需要一条染色体或一个区域（不支持全基因组视图）")
	}
	if len(req.Thresholds) == 0 {
		req.Thresholds = []int{10}
	}
	for _, t := range req.Thresholds {
		if t < 1 {
			return nil, Region{}, nil, errors.New("阈值应为正整数")
		}
	}
	var files []*BamFile
	ids := req.Files
	if req.File != "" {
		ids = []string{req.File}
	}
	for _, id := range ids {
		bf, err := s.file(id)
		if err != nil {
			return nil, Region{}, nil, err
		}
		if bf.index() == nil {
			return nil, Region{}, nil, fmt.Errorf("%s 没有索引，请先点击“建立索引”", bf.Name)
		}
		files = append(files, bf)
	}
	return f0, regs[0], files, nil
}

// regionFor maps a region of the first file onto another file by name.
func regionFor(f0, bf *BamFile, rg Region) (Region, bool) {
	tid, ok := bf.refByName[f0.Refs[rg.Tid].Name]
	if !ok {
		return Region{}, false
	}
	end := min(rg.End, bf.Refs[tid].Len)
	if end <= rg.Start {
		return Region{}, false
	}
	return Region{Tid: tid, Start: rg.Start, End: end, Name: rg.Name}, true
}

func reasonRows(m map[uint64]*reasonAcc) []reasonRow { return reasonTable(m) }

func abs64(v int64) int64 {
	if v < 0 {
		return -v
	}
	return v
}

// statsFromCounts builds region statistics from exact depth counts.
func statsFromCounts(h []hiCount, length int64, total uint64, covered int64, maxD uint32, reads int64) RegionStats {
	var st RegionStats
	st.Length, st.Total, st.Covered, st.Max, st.Reads = length, total, covered, maxD, uint64(reads)
	if length == 0 {
		return st
	}
	var dh depthHist
	dh.dense = []uint64{}
	dh.hi = h
	L := float64(length)
	st.Mean = float64(total) / L
	st.Coverage = 100 * float64(covered) / L
	var sq float64
	for _, x := range h {
		sq += float64(x.c) * float64(x.d) * float64(x.d)
	}
	st.SD = math.Sqrt(math.Max(0, sq/L-st.Mean*st.Mean))
	q := func(p float64) float64 { return float64(quantileOf(h, p, length)) }
	st.Median, st.P10, st.P90 = q(0.5), q(0.1), q(0.9)
	if len(h) > 0 {
		st.Min = h[0].d
	}
	for _, x := range []int{1, 5, 10, 20, 30, 50, 100} {
		st.Thresholds = append(st.Thresholds, Threshold{x, 100 * float64(dh.atLeast(float64(x))) / L})
	}
	st.Uniformity = 100 * float64(dh.atLeast(0.2*st.Mean)) / L
	return st
}

func (s *server) apiCompare(w http.ResponseWriter, r *http.Request) (any, error) {
	var req cmpReq
	if err := decode(r, &req); err != nil {
		return nil, err
	}
	f0, rg, files, err := s.cmpPrepare(&req)
	if err != nil {
		return nil, err
	}
	px := req.Px
	if px < 100 {
		px = 1000
	}
	slot := req.Slot
	if slot == "" {
		slot = "main"
	}
	j := s.newJob("compare", slot, func(ctx context.Context, j *Job) (any, error) {
		geo := NewSegment(rg.Tid, rg.Start, rg.End, req.Bin, min(px*2, 20000), false)
		res := &cmpResult{PolicyA: PolicyOf(req.Filter, "").String(), PolicyB: PolicyOf(req.FilterB, "").String()}
		res.Mode, res.Bin = "region", req.Bin
		so := segOut{Chrom: f0.Refs[rg.Tid].Name, Start: rg.Start, End: rg.End, Bin: geo.Bin, K: geo.K, Unit: geo.Unit, FirstUnit: geo.FirstUnit, N: len(geo.Units)}
		res.Segs = []segOut{so}
		n := so.N
		for fi, bf := range files {
			j.stage.Store(fmt.Sprintf("对比 %s (%d/%d)", bf.Name, fi+1, len(files)))
			t0 := time.Now()
			id := req.Files[fi]
			name := displayName(bf)
			sum := cmpSummary{ID: id, Name: name, Thresholds: req.Thresholds}
			mk := func(kind string) trackOut {
				return trackOut{ID: id, Name: name, Kind: kind, Segs: []trackSeg{{Mean: make([]float64, n), Cov: make([]float64, n),
					MinD: make([]uint32, n), MaxD: make([]uint32, n)}}}
			}
			ta, tb, td := mk("A"), mk("B"), mk("delta")
			td.Segs[0].AOnly, td.Segs[0].BOnly, td.Segs[0].Cnt = make([]float64, n), make([]float64, n), make([]float64, n)
			td.Segs[0].Below, td.Segs[0].Above, td.Segs[0].Low = make([]float64, n), make([]float64, n), make([]float64, n)
			frg, ok := regionFor(f0, bf, rg)
			if !ok {
				for _, t := range []*trackOut{&ta, &tb, &td} {
					t.Error, t.NoChrom = "该文件中没有对应的染色体", true
				}
				sum.Error, sum.NoChrom = "该文件中没有对应的染色体", true
				res.Tracks = append(res.Tracks, ta, tb, td)
				res.Compare = append(res.Compare, sum)
				continue
			}
			o := &CompareOpts{File: bf, Regions: []Region{frg}, Window: so.Unit, A: req.Filter, B: req.FilterB, Thresholds: req.Thresholds,
				Threads: s.nthreads(), Tracks: "none", Prog: &j.prog, CheckLE: req.sensitivityOf() != nil}
			if err := Compare(ctx, o); err != nil {
				if ctx.Err() != nil {
					return nil, ctx.Err()
				}
				if e := firstWrong(map[*BamFile]error{bf: err}); e != nil {
					return nil, e
				}
				for _, t := range []*trackOut{&ta, &tb, &td} {
					t.Error = err.Error()
				}
				sum.Error = err.Error()
				res.Tracks = append(res.Tracks, ta, tb, td)
				res.Compare = append(res.Compare, sum)
				continue
			}
			var hA, hB []hiCount
			var covA, covB int64
			var mxA, mxB uint32
			for _, iv := range o.Intervals {
				i := int((iv.Start/so.Unit - so.FirstUnit))
				if i < 0 || i >= n {
					continue
				}
				L := float64(iv.End - iv.Start)
				ta.Segs[0].Mean[i] = round2(float64(iv.sumA) / L)
				tb.Segs[0].Mean[i] = round2(float64(iv.sumB) / L)
				ta.Segs[0].Cov[i] = math.Round(1000*float64(iv.covA)/L) / 10
				tb.Segs[0].Cov[i] = math.Round(1000*float64(iv.covB)/L) / 10
				if len(iv.hA) > 0 {
					ta.Segs[0].MinD[i] = iv.hA[0].d
				}
				if len(iv.hB) > 0 {
					tb.Segs[0].MinD[i] = iv.hB[0].d
				}
				ta.Segs[0].MaxD[i], tb.Segs[0].MaxD[i] = iv.maxA, iv.maxB
				var cnt int64
				for c := 0; c < nCauses; c++ {
					v := causeBases(iv.reasons, 1<<c)
					sum.CntBy[c] += v
					cnt += v
				}
				td.Segs[0].Mean[i] = round2((float64(iv.sumA) - float64(iv.sumB)) / L)
				td.Segs[0].AOnly[i] = round2(float64(iv.aOnly) / L)
				td.Segs[0].BOnly[i] = round2(float64(iv.bOnly) / L)
				td.Segs[0].Cnt[i] = round2(float64(cnt) / L)
				var low int64 // below the threshold under A, less those that B lifts
				for _, h := range iv.hA {
					if int64(h.d) >= int64(req.Thresholds[0]) {
						break
					}
					low += int64(h.c)
				}
				td.Segs[0].Below[i], td.Segs[0].Above[i] = round3(float64(iv.lost[0])/L), round3(float64(iv.gained[0])/L)
				td.Segs[0].Low[i] = round3(float64(low-iv.gained[0]) / L)
				sum.Length += iv.End - iv.Start
				sum.SumA += iv.sumA
				sum.SumB += iv.sumB
				sum.AOnly += iv.aOnly
				sum.BOnly += iv.bOnly
				sum.Cnt += cnt
				covA += iv.covA
				covB += iv.covB
				mxA, mxB = max(mxA, iv.maxA), max(mxB, iv.maxB)
				hA, hB = mergeCounts(hA, iv.hA), mergeCounts(hB, iv.hB)
				if sum.Lost == nil {
					sum.Lost, sum.Gained = make([]int64, len(iv.lost)), make([]int64, len(iv.lost))
				}
				for k := range iv.lost {
					sum.Lost[k] += iv.lost[k]
					sum.Gained[k] += iv.gained[k]
				}
			}
			sum.StatsA = statsFromCounts(hA, sum.Length, sum.SumA, covA, mxA, o.Reads[0])
			sum.StatsB = statsFromCounts(hB, sum.Length, sum.SumB, covB, mxB, o.Reads[1])
			sum.Reasons = reasonRows(o.RegionReasons[0])
			sum.Undet = [2][3]int64{{o.Undet[0].identity, o.Undet[0].mapq255, o.Undet[0].qual}, {o.Undet[1].identity, o.Undet[1].mapq255, o.Undet[1].qual}}
			sum.Checked = o.CheckLE
			if e := o.Exceed; e != nil {
				sum.Exceed, sum.ExceedPos, sum.ExceedA, sum.ExceedB = o.ExceedN, e.Pos+1, e.A, e.B
			}
			ms := float64(time.Since(t0).Microseconds()) / 1000
			ta.Stats, tb.Stats = sum.StatsA, sum.StatsB
			ta.Ms, tb.Ms, td.Ms = ms, ms, ms
			res.Tracks = append(res.Tracks, ta, tb, td)
			res.Compare = append(res.Compare, sum)
		}
		return res, nil
	})
	return map[string]string{"job": j.ID}, nil
}

type evidResult struct {
	Header  []string    `json:"header"`
	Rows    [][]string  `json:"rows"`
	Total   int64       `json:"total"`
	Shown   int         `json:"shown"`
	Reasons []reasonRow `json:"reasons"`
	Chrom   string      `json:"chrom"`
	Start   int64       `json:"start"`
	End     int64       `json:"end"`
	Locus   string      `json:"locus"` // chrom:start-end, 1-based, for IGV
	// the selection, exactly: read-bases under A and B, their parts, and
	// the positions counted under one policy only (all records, not only
	// the rows shown)
	SumA    uint64  `json:"sumA"`
	SumB    uint64  `json:"sumB"`
	AOnly   int64   `json:"aOnly"`
	BOnly   int64   `json:"bOnly"`
	Cnt     int64   `json:"cnt"`
	Plus    int64   `json:"plus"`
	Minus   int64   `json:"minus"`
	PolicyA string  `json:"policyA"`
	PolicyB string  `json:"policyB"`
	Ms      float64 `json:"ms"`
}

// apiEvidence lists the records whose counted bases differ in a range: a
// preview of the first rows in file order (with the total), or, with
// download=1, the complete table.
func (s *server) apiEvidence(w http.ResponseWriter, r *http.Request) (any, error) {
	var req cmpReq
	if q := r.URL.Query().Get("q"); q != "" {
		if err := json.Unmarshal([]byte(q), &req); err != nil {
			return nil, fmt.Errorf("参数错误: %v", err)
		}
	} else if err := decode(r, &req); err != nil {
		return nil, err
	}
	f0, rg, files, err := s.cmpPrepare(&req)
	if err != nil {
		return nil, err
	}
	bf := files[0]
	frg, ok := regionFor(f0, bf, rg)
	if !ok {
		return nil, errors.New("该文件中没有对应的染色体")
	}
	frg.Name = fmt.Sprintf("%s:%d-%d", bf.Refs[frg.Tid].Name, frg.Start+1, frg.End)
	pa, pb := PolicyOf(req.Filter, "A"), PolicyOf(req.FilterB, "B")
	ctx := r.Context()
	t0 := time.Now()
	if r.URL.Query().Get("download") == "1" {
		name := exportBase(fmt.Sprintf("evidence_%s_%d_%d", bf.Refs[frg.Tid].Name, frg.Start+1, frg.End)) + ".tsv"
		w.Header().Set("Content-Type", "text/tab-separated-values; charset=utf-8")
		w.Header().Set("Content-Disposition", "attachment; filename*=UTF-8''"+url.PathEscape(name))
		fmt.Fprintf(w, "# depthtrace evidence (complete, not sampled): %s %s\n# A: %s\n# B: %s\n", bf.Path, frg.Name, pa.String(), pb.String())
		fmt.Fprint(w, evidHeader)
		text := &replayWriter{w: w}
		list := func() error {
			return Compare(ctx, &CompareOpts{File: bf, Regions: []Region{frg}, A: req.Filter, B: req.FilterB, Thresholds: req.Thresholds,
				Threads: s.nthreads(), Tracks: "none", EvidOut: text})
		}
		err := list()
		for s.mended(ctx, nil, &err) {
			text.rewind()
			err = list()
		}
		if err != nil {
			fmt.Fprintf(w, "# 错误: %v\n", err)
		}
		return nil, errStreamed
	}
	limit := req.Limit
	if limit <= 0 || limit > 5000 {
		limit = 500
	}
	var o *CompareOpts
	list := func() error {
		o = &CompareOpts{File: bf, Regions: []Region{frg}, A: req.Filter, B: req.FilterB, Thresholds: req.Thresholds,
			Threads: s.nthreads(), Tracks: "none", EvidLimit: limit}
		return Compare(ctx, o)
	}
	err = list()
	for s.mended(ctx, nil, &err) {
		err = list()
	}
	if err != nil {
		return nil, err
	}
	res := &evidResult{Header: strings.Split(strings.TrimSpace(strings.TrimPrefix(evidHeader, "#")), "\t"), Total: o.EvidTotal,
		Shown: len(o.Evid), Reasons: reasonRows(o.RegionReasons[0]), Chrom: bf.Refs[frg.Tid].Name, Start: frg.Start, End: frg.End,
		Locus:   fmt.Sprintf("%s:%d-%d", bf.Refs[frg.Tid].Name, frg.Start+1, frg.End),
		PolicyA: pa.String(), PolicyB: pb.String(), Ms: float64(time.Since(t0).Microseconds()) / 1000}
	for _, iv := range o.Intervals {
		res.SumA += iv.sumA
		res.SumB += iv.sumB
		res.AOnly += iv.aOnly
		res.BOnly += iv.bOnly
		for c := 0; c < nCauses; c++ {
			res.Cnt += causeBases(iv.reasons, 1<<c)
		}
	}
	for k, a := range o.RegionReasons[0] {
		if kind := int(k >> 32); kind == kindAOnly || kind == kindBOnly || kind == kindCounting {
			res.Plus += a.plus
			res.Minus += a.minus
		}
	}
	for _, e := range o.Evid {
		res.Rows = append(res.Rows, strings.Split(strings.TrimSuffix(e, "\n"), "\t"))
	}
	return res, nil
}

// policySpec writes every field of a policy in the inline form accepted by
// compare -A/-B, so the command line alone reproduces it.
func policySpec(p Policy) string {
	return fmt.Sprintf("x=%d,incl=%d,q=%d,mapq255=%s,u=%t,P=%t,minid=%g,noid=%s,minlen=%d,J=%t,s=%s,bq=%d,noqual=%s",
		p.ExcludeFlags, p.RequireFlags, p.MinMapQ, p.MapQ255, p.Unique, p.Primary, p.MinIdentity, p.IdentityUnknown,
		p.MinAlignedLength, p.CountDeletions, p.overlapRule(), p.MinBaseQuality, p.BaseQualUnknown)
}

// apiCmpManifest exports the selected comparison the way the command line
// computes it: the same lossless outputs (per-base tracks, intervals,
// reasons, complete evidence) are written to a scratch directory and their
// digests go into the manifest, so `depthtrace replay` checks the viewer's
// result exactly as it checks a CLI run. The viewer's own settings (view,
// bin, pixels) are recorded apart, as presentation. With bundle=1 the
// response is a zip of the manifest and the outputs.
func (s *server) apiCmpManifest(w http.ResponseWriter, r *http.Request) (any, error) {
	var req cmpReq
	if err := json.Unmarshal([]byte(r.URL.Query().Get("q")), &req); err != nil {
		return nil, fmt.Errorf("参数错误: %v", err)
	}
	f0, rg, files, err := s.cmpPrepare(&req)
	if err != nil {
		return nil, err
	}
	bf := files[0]
	frg, ok := regionFor(f0, bf, rg)
	if !ok {
		return nil, errors.New("该文件中没有对应的染色体")
	}
	ri := regionInfo(bf, frg, 1)
	frg.Name = ri.Region
	j := &compareJob{bf: bf, regions: []Region{frg}, thr: req.Thresholds, tracks: "all", gzip: "no", evidence: true, identity: "records"}
	j.pa, j.pb = PolicyOf(req.Filter, "A"), PolicyOf(req.FilterB, "B")
	if j.fa, err = j.pa.Filter(); err != nil {
		return nil, err
	}
	if j.fb, err = j.pb.Filter(); err != nil {
		return nil, err
	}
	j.sensitivity = req.sensitivityOf()
	thr := make([]string, len(req.Thresholds))
	for i, t := range req.Thresholds {
		thr[i] = fmt.Sprint(t)
	}
	abs, _ := filepath.Abs(bf.Path)
	argv := []string{toolName, "compare", "-i", abs, "-R", ri.Region, "-A", policySpec(j.pa), "-B", policySpec(j.pb)}
	if j.sensitivity != nil {
		argv = append(argv[:len(argv)-2], "-sensitivity")
	}
	argv = append(argv, "-T", strings.Join(thr, ","), "-tracks", "all", "-gz", "no", "-evidence", "-identity", "records", "-o", "review")
	dir, err := os.MkdirTemp("", "depthtrace-export-")
	if err != nil {
		return nil, err
	}
	defer os.RemoveAll(dir)
	o, err := runCompareJob(r.Context(), j, dir, s.nthreads())
	for s.mended(r.Context(), nil, &err) {
		o, err = runCompareJob(r.Context(), j, dir, s.nthreads())
	}
	if err != nil {
		return nil, err
	}
	m := compareManifest(j, o, argv)
	m.Workdir = ""
	for _, p := range o.Outputs {
		if err := m.addOutput(p, "numeric"); err != nil {
			return nil, err
		}
		rel, _ := filepath.Rel(dir, p)
		m.Outputs[len(m.Outputs)-1].File = rel
	}
	view := map[string]any{"mode": req.Mode, "chrom": req.Chrom, "start": req.Start, "end": req.End}
	m.Presentation = map[string]any{"source": "viewer", "view": view, "bin": req.Bin, "px": req.Px, "exported": m.Created,
		"note": "查看器按像素聚合显示；清单与摘要对应实际查询区间的无损逐碱基结果（与命令行 compare 相同的输出），视图、bin、像素宽度不参与核对"}
	base := exportBase(fmt.Sprintf("depthtrace_compare_%s_%d_%d", bf.Refs[frg.Tid].Name, frg.Start+1, frg.End))
	data, _ := json.MarshalIndent(m, "", "  ")
	data = append(data, '\n')
	if r.URL.Query().Get("bundle") != "1" {
		w.Header().Set("Content-Type", "application/json; charset=utf-8")
		w.Header().Set("Content-Disposition", "attachment; filename*=UTF-8''"+url.PathEscape(base+".manifest.json"))
		w.Write(data)
		return nil, errStreamed
	}
	w.Header().Set("Content-Type", "application/zip")
	w.Header().Set("Content-Disposition", "attachment; filename*=UTF-8''"+url.PathEscape(base+".zip"))
	zw := zip.NewWriter(w)
	add := func(name string, src io.Reader) error {
		fw, err := zw.CreateHeader(&zip.FileHeader{Name: base + "/" + name, Method: zip.Deflate, Modified: time.Now()})
		if err != nil {
			return err
		}
		_, err = io.Copy(fw, src)
		return err
	}
	if err := add("manifest.json", bytes.NewReader(data)); err != nil {
		return nil, errStreamed
	}
	for _, out := range m.Outputs {
		f, err := os.Open(filepath.Join(dir, out.File))
		if err != nil {
			return nil, errStreamed
		}
		err = add(out.File, f)
		f.Close()
		if err != nil {
			return nil, errStreamed
		}
	}
	zw.Close()
	return nil, errStreamed
}
