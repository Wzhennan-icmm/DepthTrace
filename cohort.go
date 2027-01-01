package main

// cohort: one rule, many samples, a list of targets. Gives the sample by
// target matrix, how often each target is low (over the samples that have
// its reference; the others are NA, never "low"), and the samples that
// stand out, overall and by batch.

import (
	"bufio"
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

type cohortSample struct {
	Path  string `json:"path"` // as given, for the tables
	at    string // where it is read, if elsewhere
	Name  string `json:"name"`
	Batch string `json:"batch,omitempty"`
	Note  string `json:"note,omitempty"`

	failed bool
	info   inputInfo
	refs   map[string]seqInfo // of the target chromosomes, under the target's name
	// per target; na: no value
	na    []bool
	sum   []uint64
	cov   []uint32
	min   []uint32
	reach [][]uint32 // per threshold
	reads ruleCounts
	// summary
	n, low       int
	median, mean float64
	reachPct     float64 // % of all evaluated bases at the first threshold
	dev          float64
	zDepth, zLow float64
	zDev, score  float64
	rank         int
}

type cohortTarget struct {
	Chrom      string
	Start, End int64
	Name       string
	Genes      string

	n, low           int
	lowS             []int
	mnM, mdM, mxM    float64
	batchN, batchLow map[string]int
}

func (t *cohortTarget) length() int64 { return t.End - t.Start }

type cohortJob struct {
	samples   []*cohortSample
	targets   []*cohortTarget
	rule      Policy
	f         Filter
	thr       []int
	minFrac   float64 // a target is low when a smaller share of its bases reaches thr[0]
	bedPath   string
	annot     *Annotation
	annotPath string
	fig       figArgs
	html      bool
	argv      []string
	replayOf  string
	batches   []string
}

// readTargets reads a BED file without a BAM: chromosome names are matched
// per sample later.
func readTargets(path string) ([]*cohortTarget, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []*cohortTarget
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1<<20), 1<<20)
	for ln := 1; sc.Scan(); ln++ {
		line := strings.TrimRight(sc.Text(), "\r")
		if line == "" || line[0] == '#' || strings.HasPrefix(line, "track") || strings.HasPrefix(line, "browser") {
			continue
		}
		c := bedFields(line)
		if len(c) < 3 {
			return nil, fmt.Errorf("BED 第 %d 行列数不足", ln)
		}
		s, err1 := strconv.ParseInt(c[1], 10, 64)
		e, err2 := strconv.ParseInt(c[2], 10, 64)
		if err1 != nil || err2 != nil || s < 0 {
			return nil, fmt.Errorf("BED 第 %d 行坐标错误", ln)
		}
		if s >= e {
			continue
		}
		t := &cohortTarget{Chrom: c[0], Start: s, End: e}
		if len(c) >= 4 {
			t.Name = c[3]
		}
		out = append(out, t)
	}
	return out, sc.Err()
}

// readSamples reads a sample sheet: path, and optionally the sample name
// and the batch, separated by tabs (or commas in a .csv). A header line with
// the words path/bam, sample/name and batch may give another order.
func readSamples(path string) ([]*cohortSample, error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	dir := filepath.Dir(path)
	ip, is, ib := 0, 1, 2
	exists := func(p string) bool {
		if st, err := os.Stat(p); err == nil {
			return !st.IsDir()
		}
		st, err := os.Stat(filepath.Join(dir, p))
		return err == nil && !st.IsDir()
	}
	var out []*cohortSample
	first := true
	for ln, line := range strings.Split(strings.TrimPrefix(string(data), "\ufeff"), "\n") {
		line = strings.TrimRight(line, "\r")
		if strings.TrimSpace(line) == "" {
			continue
		}
		sep := "\t"
		if !strings.Contains(line, "\t") && strings.Contains(line, ",") {
			sep = ","
		}
		c := strings.Split(line, sep)
		for i := range c {
			c[i] = strings.TrimSpace(c[i])
		}
		if first {
			first = false
			h := map[string]int{}
			for i, x := range c {
				switch strings.ToLower(strings.TrimPrefix(x, "#")) {
				case "path", "bam", "file":
					h["p"] = i + 1
				case "sample", "name", "id":
					h["s"] = i + 1
				case "batch", "group":
					h["b"] = i + 1
				}
			}
			if h["p"] > 0 && !slices.ContainsFunc(c, exists) { // not a sample called "bam"
				ip, is, ib = h["p"]-1, h["s"]-1, h["b"]-1
				continue
			}
		}
		if c[0] != "" && c[0][0] == '#' {
			continue
		}
		get := func(i int) string {
			if i >= 0 && i < len(c) {
				return c[i]
			}
			return ""
		}
		p := get(ip)
		if p == "" {
			return nil, fmt.Errorf("%s 第 %d 行没有文件路径", path, ln+1)
		}
		if !filepath.IsAbs(p) {
			if _, err := os.Stat(p); err != nil { // relative to the sheet
				p = filepath.Join(dir, p)
			}
		}
		out = append(out, &cohortSample{Path: p, Name: get(is), Batch: get(ib)})
	}
	return out, nil
}

func (s *cohortSample) file() string {
	if s.at != "" {
		return s.at
	}
	return s.Path
}

// openAll starts to open the samples.
func (j *cohortJob) openAll() *opener {
	var p []string
	for _, s := range j.samples {
		p = append(p, s.file())
	}
	return openAhead(p)
}

// compute fills sample i: the depth statistics of every target it has.
func (j *cohortJob) compute(ctx context.Context, files *opener, i int, threads int) error {
	err := j.computeOnce(ctx, files.get, i, threads)
	for wrongFile(err) {
		err = j.computeOnce(ctx, func(i int) (*BamFile, error) { return OpenBam(j.samples[i].file()) }, i, threads)
	}
	return err
}

func (j *cohortJob) computeOnce(ctx context.Context, get func(i int) (*BamFile, error), i int, threads int) error {
	s := j.samples[i]
	s.reads = ruleCounts{}
	nt := len(j.targets)
	s.na, s.sum = make([]bool, nt), make([]uint64, nt)
	s.cov, s.min = make([]uint32, nt), make([]uint32, nt)
	s.reach = make([][]uint32, len(j.thr))
	for k := range s.reach {
		s.reach[k] = make([]uint32, nt)
	}
	for i := range s.na {
		s.na[i] = true
	}
	bf, err := get(i)
	if err != nil {
		return err
	}
	defer bf.Close()
	if err := ensureIndex(ctx, bf, threads, true); err != nil {
		return err
	}
	if s.Name == "" {
		if s.Name = bf.Sample; s.Name == "" {
			s.Name = strings.TrimSuffix(bf.Name, filepath.Ext(bf.Name))
		}
	}
	var m Manifest
	m.addInput(bf)
	s.info = m.Inputs[0]
	s.info.Identity = "light"
	sq := sqLines(bf)
	s.refs = map[string]seqInfo{}
	var regs []Region
	for i, t := range j.targets {
		tid, ok := bf.RefID(t.Chrom)
		if !ok {
			continue
		}
		s.refs[t.Chrom] = sq[tid]
		if t.End > bf.Refs[tid].Len {
			continue // the reference ends before the target does
		}
		s.na[i], s.min[i] = false, math.MaxUint32
		regs = append(regs, Region{Tid: tid, Start: t.Start, End: t.End, Name: strconv.Itoa(i)})
	}
	if len(regs) == 0 {
		return nil
	}
	ivs := make([]*cmpInterval, len(regs))
	for i, r := range regs {
		k, _ := strconv.Atoi(r.Name)
		ivs[i] = &cmpInterval{ID: k, Tid: r.Tid, Start: r.Start, End: r.End}
	}
	ivx := newIntervalIndex(ivs)
	exact := map[int][]Region{}
	for _, r := range mergeRegions(regs) {
		exact[r.Tid] = append(exact[r.Tid], r)
	}
	var tasks []*task
	ix := bf.index()
	merged := mergeRegionsGap(regs, regionGap(bf))
	var total int64
	for _, r := range merged {
		total += r.End - r.Start
	}
	lens := limitsFor(bf)
	cut := newCutter(taskSize(total, 1, threads, lens), 1, total, threads, lens)
	for _, r := range merged {
		first := len(tasks)
		for a := r.Start; a < r.End; {
			b := cut.next(a, r.End)
			ch := ix.Query(r.Tid, a, b)
			tasks = append(tasks, &task{file: bf, seg: &Segment{Tid: r.Tid, Start: r.Start}, ts: a, te: b, chunks: ch, exact: exact[r.Tid]})
			a = b
		}
		for i := first + 1; i < len(tasks); i++ {
			shareWith(&tasks[i-1].share, &tasks[i].share, tasks[i-1].chunks, tasks[i].chunks)
		}
	}
	bf.proveTasks(tasks)
	var mu sync.Mutex
	zeros := sync.Pool{New: func() any { return new([]int32) }}
	err = runTasks(ctx, tasks, threads, func(w *worker, t *task) error {
		w.attach(bf)
		if err := w.timeFill(t, &j.f); err != nil {
			return err
		}
		n := int(t.te - t.ts)
		d := w.diff[:n]
		cumsum(d, d, 0)
		z := zeros.Get().(*[]int32)
		defer zeros.Put(z)
		if cap(*z) < n {
			*z = make([]int32, n)
		}
		type part struct {
			i     int
			st    depthStat
			cov   uint32
			reach []uint32
		}
		var parts []part
		ivx.each(t.seg.Tid, t.ts, t.te, func(iv *cmpInterval) {
			a, b := max(iv.Start, t.ts)-t.ts, min(iv.End, t.te)-t.ts
			p := part{i: iv.ID, st: depStat(d[a:b]), reach: make([]uint32, len(j.thr))}
			p.cov = uint32(b-a) - uint32(p.st.zeros)
			for k, T := range j.thr {
				c, _ := crossings(d[a:b], (*z)[:b-a], int32(min(T, math.MaxInt32)))
				p.reach[k] = uint32(c)
			}
			parts = append(parts, p)
		})
		mu.Lock()
		defer mu.Unlock()
		for _, p := range parts {
			s.sum[p.i] += p.st.sum
			s.cov[p.i] += p.cov
			s.min[p.i] = min(s.min[p.i], p.st.mn)
			for k := range p.reach {
				s.reach[k][p.i] += p.reach[k]
			}
		}
		s.reads.add(ruleCounts{Reads: w.reads, NoIdent: w.noIdent, MapQ255: w.mapq255, NoQual: w.noQual})
		return nil
	}, bf)
	if err != nil {
		return err
	}
	return settleAll(tasks, bf)
}

func (j *cohortJob) low(s *cohortSample, i int) bool {
	return float64(s.reach[0][i]) < j.minFrac*float64(j.targets[i].length())-1e-9
}

func (j *cohortJob) meanOf(s *cohortSample, i int) float64 {
	return float64(s.sum[i]) / float64(j.targets[i].length())
}

func medianOf(v []float64) float64 {
	if len(v) == 0 {
		return math.NaN()
	}
	c := append([]float64(nil), v...)
	sort.Float64s(c)
	if n := len(c); n%2 == 0 {
		return (c[n/2-1] + c[n/2]) / 2
	}
	return c[len(c)/2]
}

// robustZ gives (x - median) / (1.4826 MAD); when more than half the values
// are equal the mean absolute deviation stands in; no spread gives zeros.
func robustZ(v []float64) []float64 {
	out := make([]float64, len(v))
	var ok []float64
	for _, x := range v {
		if !math.IsNaN(x) {
			ok = append(ok, x)
		}
	}
	if len(ok) < 2 {
		return out
	}
	med := medianOf(ok)
	ad := make([]float64, len(ok))
	var mad, sum float64
	for i, x := range ok {
		ad[i] = math.Abs(x - med)
		sum += ad[i]
	}
	if mad = 1.4826 * medianOf(ad); mad == 0 {
		mad = 1.2533 * sum / float64(len(ok))
	}
	if mad == 0 {
		return out
	}
	for i, x := range v {
		if !math.IsNaN(x) {
			out[i] = (x - med) / mad
		}
	}
	return out
}

// sameReference turns the values of samples whose reference differs from
// the rest (another length or M5 under the same name) into NA: coordinates
// of different assemblies are not comparable.
func (j *cohortJob) sameReference() {
	type vote struct {
		key string
		n   int
	}
	for _, chrom := range j.chroms() {
		votes := map[string]int{}
		var order []string
		key := func(q seqInfo, m5 bool) string {
			if m5 {
				return q.M5
			}
			return strconv.FormatInt(q.Length, 10)
		}
		for _, pass := range []bool{false, true} { // lengths, then M5 where given
			clear(votes)
			order = order[:0]
			for _, s := range j.samples {
				if q, ok := s.refs[chrom]; ok && (!pass || q.M5 != "") {
					k := key(q, pass)
					if votes[k] == 0 {
						order = append(order, k)
					}
					votes[k]++
				}
			}
			best := vote{}
			for _, k := range order {
				if votes[k] > best.n {
					best = vote{k, votes[k]}
				}
			}
			for _, s := range j.samples {
				q, ok := s.refs[chrom]
				if !ok || pass && q.M5 == "" || key(q, pass) == best.key {
					continue
				}
				what := fmt.Sprintf("%s 的长度 %d 与多数样本 (%s) 不同", chrom, q.Length, best.key)
				if pass {
					what = chrom + " 的 M5 与多数样本不同"
				}
				if s.Note != "" {
					s.Note += "；"
				}
				s.Note += what + "，参考版本可能不一致，记为 NA"
				for i, t := range j.targets {
					if t.Chrom == chrom {
						s.na[i] = true
					}
				}
				delete(s.refs, chrom)
			}
		}
	}
}

func (j *cohortJob) chroms() (out []string) {
	seen := map[string]bool{}
	for _, t := range j.targets {
		if !seen[t.Chrom] {
			seen[t.Chrom] = true
			out = append(out, t.Chrom)
		}
	}
	return
}

func (j *cohortJob) summarize() {
	// targets
	for i, t := range j.targets {
		t.batchN, t.batchLow = map[string]int{}, map[string]int{}
		t.n, t.low, t.lowS = 0, 0, nil
		var means []float64
		for k, s := range j.samples {
			if s.na[i] {
				continue
			}
			t.n++
			t.batchN[s.Batch]++
			means = append(means, j.meanOf(s, i))
			if j.low(s, i) {
				t.low++
				t.batchLow[s.Batch]++
				t.lowS = append(t.lowS, k)
			}
		}
		t.mnM, t.mdM, t.mxM = math.NaN(), medianOf(means), math.NaN()
		for _, m := range means {
			if !(t.mnM <= m) {
				t.mnM = m
			}
			if !(t.mxM >= m) {
				t.mxM = m
			}
		}
	}
	// samples
	profile := make([][]float64, len(j.samples)) // log2 of the target mean over the sample's median
	for k, s := range j.samples {
		var means []float64
		var bases, reach, sum float64
		s.n, s.low = 0, 0
		for i, t := range j.targets {
			if s.na[i] {
				continue
			}
			s.n++
			means = append(means, j.meanOf(s, i))
			bases += float64(t.length())
			reach += float64(s.reach[0][i])
			sum += float64(s.sum[i])
			if j.low(s, i) {
				s.low++
			}
		}
		s.median, s.mean, s.reachPct = medianOf(means), math.NaN(), math.NaN()
		if s.n > 0 {
			s.mean, s.reachPct = sum/bases, 100*reach/bases
		}
		profile[k] = make([]float64, len(j.targets))
		for i := range profile[k] {
			profile[k][i] = math.NaN()
			if !s.na[i] {
				profile[k][i] = math.Log2((j.meanOf(s, i) + 0.5) / (s.median + 0.5))
			}
		}
	}
	devs := make([][]float64, len(j.samples))
	for i := range j.targets {
		var col []float64
		for k := range j.samples {
			if !math.IsNaN(profile[k][i]) {
				col = append(col, profile[k][i])
			}
		}
		if len(col) < 2 {
			continue
		}
		med := medianOf(col)
		for k := range j.samples {
			if !math.IsNaN(profile[k][i]) {
				devs[k] = append(devs[k], math.Abs(profile[k][i]-med))
			}
		}
	}
	depth, lowF, dev := make([]float64, len(j.samples)), make([]float64, len(j.samples)), make([]float64, len(j.samples))
	for k, s := range j.samples {
		depth[k], lowF[k], dev[k] = math.NaN(), math.NaN(), math.NaN()
		if s.n > 0 {
			depth[k], lowF[k] = math.Log2(s.median+0.5), float64(s.low)/float64(s.n)
			if len(devs[k]) > 0 {
				dev[k] = medianOf(devs[k])
			}
		}
		s.dev = dev[k]
	}
	zd, zl, zp := robustZ(depth), robustZ(lowF), robustZ(dev)
	order := make([]int, len(j.samples))
	for k, s := range j.samples {
		s.zDepth, s.zLow, s.zDev = zd[k], zl[k], zp[k]
		s.score = math.Max(math.Abs(zd[k]), math.Max(zl[k], zp[k]))
		if s.n == 0 {
			s.score = math.NaN()
		}
		order[k] = k
	}
	sort.SliceStable(order, func(a, b int) bool {
		x, y := j.samples[order[a]], j.samples[order[b]]
		if (x.n == 0) != (y.n == 0) {
			return y.n == 0
		}
		if x.score != y.score && x.n > 0 {
			return x.score > y.score
		}
		return x.Name < y.Name
	})
	for r, k := range order {
		j.samples[k].rank = r + 1
	}
	j.batches = nil
	for _, s := range j.samples {
		if !contains(j.batches, s.Batch) {
			j.batches = append(j.batches, s.Batch)
		}
	}
	sort.Strings(j.batches)
}

func naF(v float64, digits int) string {
	if math.IsNaN(v) || math.IsInf(v, 0) {
		return "NA"
	}
	return strconv.FormatFloat(v, 'f', digits, 64)
}

func (t *cohortTarget) freq() float64 {
	if t.n == 0 {
		return math.NaN()
	}
	return float64(t.low) / float64(t.n)
}

func (j *cohortJob) sampleNames(idx []int) string {
	if len(idx) == 0 {
		return "-"
	}
	var out []string
	for _, k := range idx {
		out = append(out, j.samples[k].Name)
	}
	return strings.Join(out, ",")
}

// write writes the tables and returns their paths.
func (j *cohortJob) write(dir string) ([]string, error) {
	var out []string
	file := func(name string, fn func(w *bufio.Writer)) error {
		p := filepath.Join(dir, name)
		f, err := os.Create(p)
		if err != nil {
			return err
		}
		hw := newHashWriter(f)
		setDigest(p, hw)
		bw := bufio.NewWriterSize(hw, 1<<18)
		fn(bw)
		err = bw.Flush()
		if e := f.Close(); err == nil {
			err = e
		}
		out = append(out, p)
		return err
	}
	T := j.thr[0]
	id := func(w *bufio.Writer, i int) {
		t := j.targets[i]
		fmt.Fprintf(w, "%d\t%s\t%s\t%d\t%d\t%d", i+1, tsvSafe(t.Name), t.Chrom, t.Start, t.End, t.length())
	}
	const idCols = "#id\tname\tchrom\tstart\tend\tlength"
	matrix := func(what string, cell func(s *cohortSample, i int) string) func(w *bufio.Writer) {
		return func(w *bufio.Writer) {
			fmt.Fprintf(w, "# %s; NA: the sample lacks this reference (or this part of it, or was aligned to another version); start/end 0-based half-open\n", what)
			fmt.Fprint(w, idCols)
			for _, s := range j.samples {
				fmt.Fprintf(w, "\t%s", s.Name)
			}
			fmt.Fprintln(w)
			for i := range j.targets {
				id(w, i)
				for _, s := range j.samples {
					if s.na[i] {
						fmt.Fprint(w, "\tNA")
					} else {
						fmt.Fprintf(w, "\t%s", cell(s, i))
					}
				}
				fmt.Fprintln(w)
			}
		}
	}
	targetRow := func(w *bufio.Writer, i int) {
		t := j.targets[i]
		id(w, i)
		g := t.Genes
		if g == "" {
			g = "-"
		}
		fmt.Fprintf(w, "\t%s\t%d\t%d\t%d\t%s\t%d/%d\t%s\t%s\t%s\t%s\n", g, t.n, len(j.samples)-t.n, t.low, naF(t.freq(), 4), t.low, t.n,
			naF(t.mnM, 2), naF(t.mdM, 2), naF(t.mxM, 2), j.sampleNames(t.lowS))
	}
	targetHead := idCols + "\tgenes\tn_samples\tn_NA\tn_low\tlow_freq\tlow_fraction\tmean_min\tmean_median\tmean_max\tlow_samples"
	lowDef := fmt.Sprintf("# low: less than %s%% of the bases of the target reach %dx; low_freq = n_low / n_samples, samples without the reference (NA) are in neither\n", trimZeros(fmt.Sprintf("%.4f", 100*j.minFrac)), T)
	steps := []struct {
		name string
		fn   func(w *bufio.Writer)
	}{
		{"samples.tsv", func(w *bufio.Writer) {
			fmt.Fprint(w, lowDef)
			fmt.Fprintf(w, "# robust z = (x - median) / (1.4826 MAD) over the samples: z_depth of log2(median target depth), z_low of the share of low targets, z_profile of the median deviation of the target-to-target pattern; outlier_score = max(|z_depth|, z_low, z_profile)\n")
			fmt.Fprintf(w, "#rank\tsample\tbatch\toutlier_score\tz_depth\tz_low\tz_profile\tn_targets\tn_NA\tn_low\tlow(%%)\tmedian_depth\tmean_depth\treach_%d(%%)\tprofile_deviation\treads\tmapq255\tpath\tnote\n", T)
			byRank := make([]*cohortSample, len(j.samples))
			for _, s := range j.samples {
				byRank[s.rank-1] = s
			}
			for _, s := range byRank {
				low := math.NaN()
				if s.n > 0 {
					low = 100 * float64(s.low) / float64(s.n)
				}
				score := func(v float64) string {
					if s.n == 0 {
						return "NA"
					}
					return naF(v, 2)
				}
				fmt.Fprintf(w, "%d\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%s\t%s\n", s.rank, s.Name, tsvSafe(s.Batch), score(s.score), score(s.zDepth), score(s.zLow), score(s.zDev),
					s.n, len(j.targets)-s.n, s.low, naF(low, 2), naF(s.median, 2), naF(s.mean, 2), naF(s.reachPct, 2), naF(s.dev, 4), s.reads.Reads, s.reads.MapQ255, tsvSafe(s.Path), tsvSafe(s.Note))
			}
		}},
		{"targets.tsv", func(w *bufio.Writer) {
			fmt.Fprint(w, lowDef)
			fmt.Fprintln(w, targetHead)
			for i := range j.targets {
				targetRow(w, i)
			}
		}},
		{"recurrent.tsv", func(w *bufio.Writer) {
			fmt.Fprint(w, lowDef)
			fmt.Fprintln(w, "# targets low in at least one sample, most frequent first")
			fmt.Fprintln(w, targetHead)
			for _, i := range j.recurrent() {
				targetRow(w, i)
			}
		}},
		{"batches.tsv", func(w *bufio.Writer) {
			fmt.Fprint(w, lowDef)
			fmt.Fprintf(w, "#batch\tn_samples\tmedian_depth\tlow(%%)\ttargets_low_in_all\ttargets_low_in_half\tsamples\n")
			for _, b := range j.batches {
				var med, low []float64
				var idx []int
				for k, s := range j.samples {
					if s.Batch == b {
						idx = append(idx, k)
						if s.n > 0 {
							med, low = append(med, s.median), append(low, 100*float64(s.low)/float64(s.n))
						}
					}
				}
				all, half := 0, 0
				for _, t := range j.targets {
					if n := t.batchN[b]; n > 0 {
						if t.batchLow[b] == n {
							all++
						}
						if 2*t.batchLow[b] >= n {
							half++
						}
					}
				}
				fmt.Fprintf(w, "%s\t%d\t%s\t%s\t%d\t%d\t%s\n", tsvSafe(b), len(idx), naF(medianOf(med), 2), naF(medianOf(low), 2), all, half, j.sampleNames(idx))
			}
		}},
		{"matrix_mean.tsv", matrix("mean depth of each target in each sample", func(s *cohortSample, i int) string { return naF(j.meanOf(s, i), 2) })},
	}
	if len(j.batches) > 1 {
		steps = append(steps, struct {
			name string
			fn   func(w *bufio.Writer)
		}{"targets_by_batch.tsv", func(w *bufio.Writer) {
			fmt.Fprint(w, lowDef)
			fmt.Fprintln(w, idCols+"\tbatch\tn_samples\tn_low\tlow_freq")
			for i, t := range j.targets {
				for _, b := range j.batches {
					id(w, i)
					f := math.NaN()
					if t.batchN[b] > 0 {
						f = float64(t.batchLow[b]) / float64(t.batchN[b])
					}
					fmt.Fprintf(w, "\t%s\t%d\t%d\t%s\n", tsvSafe(b), t.batchN[b], t.batchLow[b], naF(f, 4))
				}
			}
		}})
	}
	for k, T := range j.thr {
		steps = append(steps, struct {
			name string
			fn   func(w *bufio.Writer)
		}{fmt.Sprintf("matrix_reach_%d.tsv", T), matrix(fmt.Sprintf("%% of the bases of each target with depth >= %d", T), func(s *cohortSample, i int) string {
			return naF(100*float64(s.reach[k][i])/float64(j.targets[i].length()), 2)
		})})
	}
	for _, x := range steps {
		if err := file(x.name, x.fn); err != nil {
			return nil, err
		}
	}
	return out, nil
}

// recurrent lists the targets low in at least one sample: by frequency,
// then by the number of samples, then in the given order.
func (j *cohortJob) recurrent() []int {
	var idx []int
	for i, t := range j.targets {
		if t.low > 0 {
			idx = append(idx, i)
		}
	}
	sort.SliceStable(idx, func(a, b int) bool {
		x, y := j.targets[idx[a]], j.targets[idx[b]]
		if p, q := x.low*y.n, y.low*x.n; p != q {
			return p > q
		}
		return x.low > y.low
	})
	return idx
}

func (j *cohortJob) main(ctx context.Context, dir string, threads int) int {
	t0 := time.Now()
	fail := func(err error) int {
		printError(err)
		return 1
	}
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return fail(err)
	}
	bad := 0
	files := j.openAll()
	defer files.stop()
	for i, s := range j.samples {
		if err := j.compute(ctx, files, i, threads); err != nil {
			if ctx.Err() != nil {
				return fail(ctx.Err())
			}
			s.failed, s.Note = true, "读取失败: "+err.Error()
			for k := range s.na {
				s.na[k] = true
			}
			bad++
			fmt.Fprintf(os.Stderr, "[%d/%d] %s: 错误: %v\n", i+1, len(j.samples), s.Path, err)
			continue
		}
		if len(j.samples) <= 50 || (i+1)%50 == 0 || i+1 == len(j.samples) {
			fmt.Fprintf(os.Stderr, "[%d/%d] %s\n", i+1, len(j.samples), s.Name)
		}
	}
	if bad == len(j.samples) {
		return fail(errors.New("所有样本都无法读取"))
	}
	// names must be unique: they head the matrix columns
	seen := map[string]int{}
	for _, s := range j.samples {
		if s.Name == "" {
			s.Name = filepath.Base(s.Path)
		}
		s.Name = strings.NewReplacer("\t", " ", "\n", " ", "\r", " ", ",", "_").Replace(s.Name)
		seen[s.Name]++
		if n := seen[s.Name]; n > 1 {
			s.Name = fmt.Sprintf("%s#%d", s.Name, n)
		}
	}
	j.sameReference()
	if j.annot != nil {
		for _, t := range j.targets {
			t.Genes = geneNames(j.annot, t.Chrom, t.Start, t.End)
		}
	}
	j.summarize()
	outputs, err := j.write(dir)
	if err != nil {
		return fail(err)
	}
	m := j.manifest(threads)
	add := func(paths []string, kind string) error {
		for _, p := range paths {
			if err := m.addOutput(p, kind); err != nil {
				return err
			}
			rel, _ := filepath.Rel(dir, p)
			m.Outputs[len(m.Outputs)-1].File = rel
		}
		return nil
	}
	if err := add(outputs, "numeric"); err != nil {
		return fail(err)
	}
	var figs []string
	if j.html {
		p := filepath.Join(dir, "cohort.html")
		if err := j.writeHTML(p); err != nil {
			return fail(err)
		}
		figs = append(figs, p)
	}
	if j.fig.on() {
		files, err := j.figures(dir)
		if err != nil {
			return fail(err)
		}
		figs = append(figs, files...)
		m.Presentation["figure"] = j.fig.params()
	}
	if err := add(figs, "figure"); err != nil {
		return fail(err)
	}
	if err := m.write(filepath.Join(dir, "manifest.json")); err != nil {
		return fail(err)
	}
	j.report(dir)
	fmt.Fprintf(os.Stderr, "输出目录: %s（清单 manifest.json）\n完成，用时 %.2fs（%d 线程）\n", dir, time.Since(t0).Seconds(), threads)
	if bad > 0 {
		fmt.Fprintf(os.Stderr, "警告: %d 个样本读取失败，已记为 NA（见 samples.tsv 的 note 列）\n", bad)
		return 1
	}
	return 0
}

func (j *cohortJob) report(dir string) {
	rec := j.recurrent()
	fmt.Fprintf(os.Stderr, "%d 个样本 × %d 个靶区；低覆盖 = 深度 ≥%d× 的碱基不足 %s%%\n", len(j.samples), len(j.targets), j.thr[0], trimZeros(fmt.Sprintf("%.4f", 100*j.minFrac)))
	fmt.Fprintf(os.Stderr, "%d 个靶区至少在一个样本中低覆盖；出现最多的:\n", len(rec))
	for n, i := range rec {
		if n == 5 {
			fmt.Fprintf(os.Stderr, "    … 其余见 recurrent.tsv\n")
			break
		}
		t := j.targets[i]
		name := t.Name
		if name == "" {
			name = fmt.Sprintf("%s:%d-%d", t.Chrom, t.Start+1, t.End)
		}
		fmt.Fprintf(os.Stderr, "    %-24s %d/%d 个样本\n", name, t.low, t.n)
	}
	fmt.Fprintln(os.Stderr, "偏离最大的样本:")
	for r := 1; r <= min(3, len(j.samples)); r++ {
		for _, s := range j.samples {
			if s.rank == r && s.n > 0 {
				fmt.Fprintf(os.Stderr, "    %-24s 得分 %s（深度 z %s，低覆盖靶区 %d/%d，中位深度 %s×）\n", s.Name, naF(s.score, 2), naF(s.zDepth, 2), s.low, s.n, naF(s.median, 1))
			}
		}
	}
	for _, s := range j.samples {
		if s.Note != "" {
			fmt.Fprintf(os.Stderr, "注意: %s: %s\n", s.Name, s.Note)
		}
	}
}

func (j *cohortJob) manifest(threads int) *Manifest {
	m := newManifest("cohort", j.argv)
	list := make([]map[string]any, len(j.samples))
	m.Counts = map[string]uint64{}
	for i, s := range j.samples {
		in := s.info
		if in.Path == "" {
			abs, _ := filepath.Abs(s.Path)
			in = inputInfo{Role: "bam", Path: s.Path, AbsPath: abs}
		}
		in.Path = s.Path // as the tables show it
		m.Inputs = append(m.Inputs, in)
		list[i] = map[string]any{"name": s.Name, "batch": s.Batch, "note": s.Note}
	}
	m.Policies = map[string]Policy{"policy": j.rule}
	for i, t := range j.targets {
		m.Regions = append(m.Regions, RegionInfo{ID: i + 1, Name: t.Name, Chrom: t.Chrom, Start: t.Start, End: t.End, Region: fmt.Sprintf("%s:%d-%d", t.Chrom, t.Start+1, t.End)})
	}
	m.Params = map[string]any{"mode": "cohort", "thresholds": j.thr, "min_fraction": j.minFrac, "samples": list, "bed": j.bedPath, "html": j.html}
	if j.annotPath != "" {
		m.addAnnotation(j.annotPath)
	}
	if j.replayOf != "" {
		m.Params["replay_of"] = j.replayOf
	}
	m.Presentation = map[string]any{"gzip": "no", "zlevel": bgzfLevel, "threads": threads}
	m.Definitions = map[string]string{
		"low":       "靶区在一个样本中为低覆盖：深度 ≥ T（第一个阈值）的碱基占靶区长度的比例 < min_fraction",
		"low_freq":  "低覆盖样本数 / 有该参考序列的样本数；缺少参考序列（或该段、或参考版本不一致）的样本记为 NA，不计入分子和分母",
		"outlier":   "robust z = (x − 中位数) / (1.4826·MAD)（MAD 为 0 时用平均绝对偏差 ×1.2533）；z_depth 取 log2(靶区平均深度的中位数 + 0.5)，z_low 取低覆盖靶区比例，z_profile 取各靶区相对深度偏离群体中位数的程度；outlier_score = max(|z_depth|, z_low, z_profile)",
		"reference": "同名参考序列的长度或 M5 与多数样本不同时，该样本在这条序列上的靶区记为 NA 并注明",
	}
	low := 0
	for _, t := range j.targets {
		if t.low > 0 {
			low++
		}
	}
	m.Summary = map[string]any{"samples": len(j.samples), "targets": len(j.targets), "targets_low_in_any": low}
	return m
}

// ---------------------------------------------------------------- command line

func runCohort(args []string) int {
	fs := flag.NewFlagSet("cohort", flag.ExitOnError)
	var ins, regs, batches multiFlag
	fs.Var(&ins, "i", "输入 BAM 或 CRAM（可多次；也可直接列在命令末尾）")
	list := fs.String("l", "", "样本表：每行一个 BAM 或 CRAM，制表符分隔 路径、样本名、批次（后两列可省；首行可为 path sample batch 表头）")
	fs.Var(&batches, "batch", "只统计这些批次（可多次）")
	out := fs.String("o", "", "输出目录")
	fs.StringVar(out, "out", "", "同 -o")
	bed := fs.String("b", "", "靶区 BED 文件（每行一个靶区，保留名称和顺序）")
	fs.Var(&regs, "R", "靶区，如 chr1:100,001-110,000（可多次或逗号分隔）")
	fs.Var(&regs, "region", "同 -R")
	gff := fs.String("g", "", "基因注释 GFF3/GTF/BED：标出靶区所在基因，-G 按它找基因")
	genes := fs.String("G", "", "按基因指定靶区：基因名/ID，逗号分隔，或 @文件；需要 -g")
	feature := fs.String("f", "CDS", "-G 取基因的哪一部分: gene | exon | CDS")
	polA := fs.String("A", "default", "计数规则：JSON 文件，或 \"default\"、\"q=30,P\" 这样的简写")
	thr := fs.String("T", "20", "覆盖阈值（可逗号分隔多个；第一个用于判断低覆盖）")
	frac := fs.Float64("F", 0.95, "靶区中深度 ≥T 的碱基比例低于此值即为低覆盖（0–1，或 1–100 的百分数）")
	html := fs.Bool("html", true, "写出可交互的 cohort.html（按批次筛选、排序、热图，单个文件，离线可用）")
	var fig figArgs
	fs.StringVar(&fig.formats, "fig", "", "同时画静态热图: svg、pdf 或 svg,pdf")
	fs.IntVar(&fig.width, "width", 1200, "图宽（像素）")
	fs.StringVar(&fig.theme, "theme", "light", "图的配色: light | dark")
	fs.StringVar(&fig.lang, "lang", "zh", "图中文字: zh | en（PDF 固定为 en）")
	addRefFlag(fs)
	threads := addThreadsFlag(fs)
	addIndexFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, `用法: depthtrace cohort -l samples.tsv (-b 靶区.bed | -G 基因 -g 注释) -T 20 -o 目录 [-A 规则] [-F 0.95] [-batch 批次]

整批样本 × 靶区：哪些靶区在许多样本中都低覆盖，哪些样本偏离群体。
输出: samples.tsv（按异常程度排序）、targets.tsv、recurrent.tsv（重复低覆盖，按频率排序）、batches.tsv、
     matrix_mean.tsv 和 matrix_reach_T.tsv（样本 × 靶区矩阵）、cohort.html（可交互）、manifest.json（可用 replay 复算）
样本缺少某条参考序列时该靶区为 NA，不计入频率的分子和分母。`)
		fs.PrintDefaults()
	}
	localize(fs, "cohort")
	ins = append(ins, parseArgs(fs, args)...)
	fail := func(code int, err error) int {
		printError(err)
		return code
	}
	if *out == "" || len(ins) == 0 && *list == "" {
		fs.Usage()
		return 2
	}
	if err := useThreads(threads); err != nil {
		return fail(2, err)
	}
	if err := fig.check(); err != nil {
		return fail(2, err)
	}
	j := &cohortJob{bedPath: *bed, annotPath: *gff, fig: fig, html: *html, argv: os.Args}
	var err error
	if j.rule, err = ParsePolicy(*polA, ""); err != nil {
		return fail(2, fmt.Errorf("规则: %w", err))
	}
	if err := j.setRule(*frac, *thr); err != nil {
		return fail(2, err)
	}
	for _, p := range ins {
		j.samples = append(j.samples, &cohortSample{Path: p})
	}
	if *list != "" {
		more, err := readSamples(*list)
		if err != nil {
			return fail(1, err)
		}
		j.samples = append(j.samples, more...)
	}
	if len(batches) > 0 {
		var want []string
		for _, b := range batches {
			for _, x := range strings.Split(b, ",") {
				want = append(want, strings.TrimSpace(x))
			}
		}
		var keep []*cohortSample
		for _, s := range j.samples {
			if contains(want, s.Batch) {
				keep = append(keep, s)
			}
		}
		if len(keep) == 0 {
			return fail(2, fmt.Errorf("样本表中没有批次 %s", strings.Join(want, "、")))
		}
		j.samples = keep
	}
	if len(j.samples) == 0 {
		return fail(2, errors.New("没有样本"))
	}
	if *gff != "" {
		if j.annot, err = LoadAnnotation(*gff, nil); err != nil {
			return fail(1, fmt.Errorf("读取注释失败: %w", err))
		}
	}
	if *bed != "" {
		ts, err := readTargets(*bed)
		if err != nil {
			return fail(1, err)
		}
		j.targets = append(j.targets, ts...)
	}
	if len(regs) > 0 || *genes != "" {
		ts, err := j.resolve(regs, *genes, *feature)
		if err != nil {
			return fail(2, err)
		}
		j.targets = append(j.targets, ts...)
	}
	if len(j.targets) == 0 {
		return fail(2, errors.New("需要用 -b、-R 或 -G 指定靶区"))
	}
	ctx, cancel := signalContext()
	defer cancel()
	return j.main(ctx, *out, *threads)
}

func (j *cohortJob) setRule(frac float64, thr string) (err error) {
	if frac > 1 {
		frac /= 100
	}
	if !(frac > 0 && frac <= 1) {
		return errors.New("-F 应为 0–1 的小数或 1–100 的百分数")
	}
	j.minFrac = frac
	if j.thr, err = parseThresholds(thr); err != nil {
		return err
	}
	if j.f, err = j.rule.Filter(); err != nil {
		return err
	}
	j.rule = PolicyOf(j.f, j.rule.Name)
	return nil
}

// resolve turns -R and -G into targets with the references of the first
// sample that has them.
func (j *cohortJob) resolve(regs multiFlag, genes, feature string) ([]*cohortTarget, error) {
	var last error
	for _, s := range j.samples {
		bf, err := OpenBam(s.Path)
		if err != nil {
			last = err
			continue
		}
		rs, err := (&compareArgs{regions: regs, genes: genes, feature: feature}).regionList(bf, j.annot)
		if err != nil {
			bf.Close()
			last = err
			continue
		}
		var out []*cohortTarget
		for _, r := range rs {
			out = append(out, &cohortTarget{Chrom: bf.Refs[r.Tid].Name, Start: r.Start, End: r.End, Name: r.Name})
		}
		bf.Close()
		return out, nil
	}
	return nil, last
}

// cohortFromManifest rebuilds a cohort run for replay.
func cohortFromManifest(m *Manifest, an *Annotation) (*cohortJob, error) {
	a, err := argsFromManifest(m)
	if err != nil {
		return nil, err
	}
	j := &cohortJob{rule: m.Policies["policy"], annot: an, bedPath: a.bed}
	if v, ok := m.Params["html"].(bool); ok {
		j.html = v
	}
	frac, _ := m.Params["min_fraction"].(float64)
	if err := j.setRule(frac, a.thr); err != nil {
		return nil, err
	}
	if m.Annotation != nil {
		j.annotPath = a.gff
	}
	var list []cohortSample
	data, _ := json.Marshal(m.Params["samples"])
	if err := json.Unmarshal(data, &list); err != nil || len(list) != len(m.Inputs) {
		return nil, errors.New("清单中的样本列表不完整")
	}
	for i, in := range m.Inputs {
		p := in.AbsPath
		if _, err := os.Stat(p); err != nil {
			p = in.Path
		}
		j.samples = append(j.samples, &cohortSample{Path: in.Path, at: p, Name: list[i].Name, Batch: list[i].Batch})
	}
	for _, r := range m.Regions {
		j.targets = append(j.targets, &cohortTarget{Chrom: r.Chrom, Start: r.Start, End: r.End, Name: r.Name})
	}
	if len(j.targets) == 0 {
		return nil, errors.New("清单中没有靶区")
	}
	return j, nil
}
