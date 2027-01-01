package main

// Command-line front ends of the comparison: compare, evidence, replay and
// policy.

import (
	"bufio"
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"sort"
	"strconv"
	"strings"
	"time"
)

type compareArgs struct {
	in, out, bed, polA, polB, thr, tracks, gzip string
	identity                                    string
	regions                                     multiFlag
	window                                      int64
	evidence, profile, sensitivity              bool
	threads, cacheMB, zlevel                    *int
	flips, gff, genes, feature                  string
	fig                                         figArgs
	from                                        *Manifest // replay: rules, regions and their names come from here
}

func addCompareFlags(fs *flag.FlagSet, a *compareArgs, withOut bool) {
	fs.StringVar(&a.in, "i", "", "输入 BAM 或 CRAM（坐标排序）")
	fs.StringVar(&a.in, "bam", "", "同 -i")
	fs.Var(&a.regions, "R", "比较的区域，如 chr1:100,001-110,000（可多次或逗号分隔）")
	fs.Var(&a.regions, "region", "同 -R")
	fs.StringVar(&a.bed, "b", "", "比较的区域 BED 文件（每行一个区间，保留名称和顺序）")
	fs.StringVar(&a.polA, "A", "default", "规则 A：JSON 文件（depthtrace policy 生成），或 \"default\"、\"q=30,P\" 这样的简写")
	fs.StringVar(&a.polA, "policy-a", "default", "同 -A")
	fs.StringVar(&a.polB, "B", "", "规则 B（同 -A）")
	fs.StringVar(&a.polB, "policy-b", "", "同 -B")
	fs.BoolVar(&a.sensitivity, "sensitivity", false, "不可判断属性的敏感性：规则 B = 规则 A 但把不可判断的 reads（MAPQ=255、一致度无法计算、"+
		"没有碱基质量）全部去除；差值只能 ≥ 0，阈值下穿的位置就是结论依赖这些 reads 的位置")
	fs.Int64Var(&a.window, "w", 0, "把每个区域再按此窗口 (bp) 切成区间统计；0 = 每个区域一行")
	fs.StringVar(&a.thr, "T", "10", "覆盖阈值（可逗号分隔多个）：统计 A≥T 而 B<T（下穿）与 B≥T 而 A<T（上穿）的碱基数")
	fs.StringVar(&a.tracks, "tracks", "auto", "逐碱基 bedGraph 轨道: all（A、B、差值及各部分）| delta（只写差值和各部分）| none | auto（区域合计 ≤10 Mb 时 all，否则 delta）")
	fs.StringVar(&a.flips, "flips", "auto", "阈值区间 threshold_T.bed：把每个比较到的碱基按阈值状态连成区间（新下穿、新上穿、持续低覆盖、持续达标）:\n"+
		"all 四种都写 | changes 只写新下穿和新上穿 | none | auto（区域合计 ≤1 Mb 时 all，否则 changes）")
	fs.StringVar(&a.gff, "g", "", "基因注释 GFF3/GTF/BED：阈值区间标出所在基因，图中画基因轨道，-G 按它找基因")
	fs.StringVar(&a.genes, "G", "", "按基因指定比较的区域：基因名/ID，逗号分隔，或 @文件（每行一个）；需要 -g")
	fs.StringVar(&a.feature, "f", "gene", "-G 取基因的哪一部分: gene（整个基因）| exon | CDS（各外显子/编码区，合并所有转录本）")
	a.fig.addFlags(fs)
	fs.StringVar(&a.gzip, "gz", "auto", "bedGraph、阈值区间与证据文件是否 BGZF 压缩: auto（区域合计 >10 Mb 时压缩）| yes | no")
	fs.BoolVar(&a.evidence, "evidence", false, "同时写出所有差异记录的证据明细 evidence.tsv(.gz)（也可之后用 depthtrace evidence 只回读候选区间）")
	fs.StringVar(&a.identity, "identity", "light", "清单记录的输入身份: light（大小、修改时间、头部、索引）| records（另加比较区域内记录内容的摘要，"+
		"不受重新压缩影响）| file（再加整个输入文件的 SHA-256，适合归档）")
	fs.BoolVar(&a.profile, "profile", false, "结束时输出性能剖析")
	if withOut {
		fs.StringVar(&a.out, "o", "", "输出目录")
		fs.StringVar(&a.out, "out", "", "同 -o")
	}
	addRefFlag(fs)
	a.threads = addThreadsFlag(fs)
	addIndexFlag(fs)
	a.cacheMB = fs.Int("cache", 0, "相邻任务共用的解压块缓存 (MB)，长读长数据可少解压一些边界块；0 = 关闭")
	a.zlevel = addZLevelFlag(fs)
}

func parseThresholds(s string) ([]int, error) {
	var out []int
	for _, x := range strings.Split(s, ",") {
		x = strings.TrimSpace(x)
		if x == "" {
			continue
		}
		v, err := strconv.Atoi(x)
		if err != nil || v < 1 {
			return nil, fmt.Errorf("阈值 %q 应为正整数", x)
		}
		out = append(out, v)
	}
	if len(out) == 0 {
		out = []int{10}
	}
	return out, nil
}

// compareJob is everything needed to run (or replay) a comparison.
type compareJob struct {
	bf          *BamFile
	pa, pb      Policy
	fa, fb      Filter
	regions     []Region
	bedPath     string
	window      int64
	thr         []int
	tracks      string
	gzip        string
	evidence    bool
	identity    string
	sensitivity *sensitivityInfo // B was derived from A (sensitivityPolicy)
	flips       string           // auto | all | changes | none
	annot       *Annotation
	annotPath   string
	fig         figArgs
	legacy      bool // replay of a manifest before /3: only the files it has
}

// policies returns the two rules: from the command line, or, on replay, as
// the manifest recorded them.
func (a *compareArgs) policies() (pa, pb Policy, sens *sensitivityInfo, err error) {
	if a.from != nil {
		pa, pb = a.from.Policies["A"], a.from.Policies["B"]
		return pa, pb, a.from.sensitivity(), nil
	}
	if a.polB == "" && !a.sensitivity {
		return pa, pb, nil, errors.New("需要 -B 规则 B（例如 -B \"q=30,P\"），或用 -sensitivity")
	}
	if a.polB != "" && a.sensitivity {
		return pa, pb, nil, errors.New("-sensitivity 自动生成规则 B，不能同时给出 -B")
	}
	if pa, err = ParsePolicy(a.polA, "A"); err != nil {
		return pa, pb, nil, fmt.Errorf("规则 A: %w", err)
	}
	if a.sensitivity {
		var info sensitivityInfo
		if pb, info, err = sensitivityPolicy(pa); err != nil {
			return pa, pb, nil, fmt.Errorf("-sensitivity: %w", err)
		}
		return pa, pb, &info, nil
	}
	if pb, err = ParsePolicy(a.polB, "B"); err != nil {
		return pa, pb, nil, fmt.Errorf("规则 B: %w", err)
	}
	return pa, pb, nil, nil
}

// regionList collects the compared regions: -R, -b and -G, or the regions
// of the manifest being replayed, with the names they had (none stays none).
func (a *compareArgs) regionList(bf *BamFile, an *Annotation) ([]Region, error) {
	var out []Region
	if a.from != nil {
		for _, r := range a.from.Regions {
			tid, ok := bf.RefID(r.Chrom)
			if !ok {
				return nil, fmt.Errorf("输入文件中没有参考序列 %q", r.Chrom)
			}
			if r.Start < 0 || r.End > bf.Refs[tid].Len || r.Start >= r.End {
				return nil, fmt.Errorf("清单中的区域 %s 超出参考序列长度 (%d)", r.Region, bf.Refs[tid].Len)
			}
			out = append(out, Region{Tid: tid, Start: r.Start, End: r.End, Name: r.Name})
		}
		return out, nil
	}
	for _, rs := range a.regions {
		for _, r := range splitRegionList(rs) {
			if strings.TrimSpace(r) == "" {
				continue
			}
			reg, err := bf.ParseRegion(r)
			if err != nil {
				return nil, err
			}
			reg.Name = strings.TrimSpace(r)
			out = append(out, reg)
		}
	}
	if a.bed != "" {
		rs, err := ReadBed(bf, a.bed)
		if err != nil {
			return nil, err
		}
		out = append(out, rs...)
	}
	if a.genes != "" {
		rs, err := geneRegions(bf, an, a.genes, a.feature)
		if err != nil {
			return nil, err
		}
		out = append(out, rs...)
	}
	return out, nil
}

func (a *compareArgs) job(ctx context.Context) (j *compareJob, err error) {
	if a.in == "" {
		return nil, errors.New("需要 -i 输入文件")
	}
	j = &compareJob{bedPath: a.bed, window: a.window, tracks: a.tracks, gzip: a.gzip, evidence: a.evidence, identity: a.identity,
		flips: a.flips, annotPath: a.gff, fig: a.fig, legacy: a.from != nil && a.from.Format != manifestFormat}
	switch j.identity {
	case "":
		j.identity = "light"
	case "light", "records", "file":
	default:
		return nil, errors.New("-identity 只能是 light、records 或 file")
	}
	if j.pa, j.pb, j.sensitivity, err = a.policies(); err != nil {
		return nil, err
	}
	if j.fa, err = j.pa.Filter(); err != nil {
		return nil, fmt.Errorf("规则 A: %w", err)
	}
	if j.fb, err = j.pb.Filter(); err != nil {
		return nil, fmt.Errorf("规则 B: %w", err)
	}
	// the saved policies are the normalized filters, all fields written out
	nameA, nameB := j.pa.Name, j.pb.Name
	j.pa, j.pb = PolicyOf(j.fa, nameA), PolicyOf(j.fb, nameB)
	if j.thr, err = parseThresholds(a.thr); err != nil {
		return nil, err
	}
	if a.window < 0 {
		return nil, errors.New("-w 不能为负数")
	}
	for _, x := range []struct {
		flag, v string
		ok      []string
	}{{"-tracks", a.tracks, []string{"auto", "all", "delta", "none"}}, {"-gz", a.gzip, []string{"auto", "yes", "no"}},
		{"-flips", a.flips, []string{"auto", "all", "changes", "none"}}} {
		if !contains(x.ok, x.v) {
			return nil, fmt.Errorf("%s 只能是 %s", x.flag, strings.Join(x.ok, "、"))
		}
	}
	if err = j.fig.check(); err != nil {
		return nil, err
	}
	if a.genes != "" && a.gff == "" {
		return nil, errors.New("-G 需要用 -g 指定注释文件")
	}
	if a.gff != "" {
		if j.annot, err = LoadAnnotation(a.gff, nil); err != nil {
			return nil, fmt.Errorf("读取注释失败: %w", err)
		}
	}
	bf, err := OpenBam(a.in)
	if err != nil {
		return nil, err
	}
	defer func() {
		if err != nil {
			bf.Close()
		}
	}()
	j.bf = bf
	if a.from != nil && a.from.Inputs[0].Format != bf.cramVersion() {
		j.identity = "light" // digests of BAM and CRAM records cannot be compared
	}
	if err = ensureIndex(ctx, j.bf, *a.threads, true); err != nil {
		return nil, err
	}
	if j.regions, err = a.regionList(j.bf, j.annot); err != nil {
		return nil, err
	}
	if len(j.regions) == 0 {
		return nil, errors.New("需要用 -R、-b 或 -G 指定比较的区域")
	}
	return j, nil
}

func runCompare(args []string) int {
	fs := flag.NewFlagSet("compare", flag.ExitOnError)
	var a compareArgs
	addCompareFlags(fs, &a, true)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, `用法: depthtrace compare -i in.bam -R 区域 [-b 区域.bed] -A 规则A -B 规则B -o 输出目录 [选项]

在同一次解压中按两套计数规则计算同一区域的逐碱基深度并精确比较：
Δ(x) = D_A(x) − D_B(x)；差值按固定顺序分成互斥的三部分：只在 A 中计数的记录（按 B 的排除原因组合归类）、
只在 B 中计数的记录（按 A 的原因组合）、两套规则都计数但计数方式不同（缺失 D、配对重叠）。三部分之和等于总差。

规则写法: JSON 文件（depthtrace policy -q 30 -P > B.json），或简写 "default"、"q=30,P"、"x=3844,minid=0.95"、"u,mapq255=drop"
输出: intervals.tsv（每个区间 A/B 深度和、均值、中位数、覆盖度、阈值翻转与各部分）、reasons.tsv（原因组合）、
     depth_*.bedGraph（逐碱基轨道，0-based 左闭右开）、manifest.json（复算清单），-evidence 时 evidence.tsv
选项:`)
		fs.PrintDefaults()
	}
	localize(fs, "compare")
	if files := parseArgs(fs, args); a.in == "" && len(files) > 0 {
		a.in = files[0]
	}
	if a.out == "" {
		fs.Usage()
		return 2
	}
	return compareMain(&a, os.Args, "")
}

// compareMain runs a comparison into a.out and writes its manifest. replay
// (non-empty) is the manifest being replayed, recorded in the new one.
func compareMain(a *compareArgs, argv []string, replay string) int {
	if err := useThreads(a.threads); err != nil {
		printError(err)
		return 2
	}
	if err := setZLevel(*a.zlevel); err != nil {
		printError(err)
		return 2
	}
	if a.profile {
		prof.enable()
	}
	blkCache, cacheAll = newBlockCache(int64(*a.cacheMB)<<20), false
	ctx, cancel := signalContext()
	defer cancel()
	t0 := time.Now()
	j, err := a.job(ctx)
	if err != nil {
		printError(err)
		return 2
	}
	defer j.bf.Close()
	o, err := runCompareJob(ctx, j, a.out, *a.threads)
	if err != nil {
		printError(err)
		return 1
	}
	m := compareManifest(j, o, argv)
	if replay != "" {
		m.Params["replay_of"] = replay
	}
	for _, p := range o.Outputs {
		if err := m.addOutput(p, "numeric"); err != nil {
			printError(err)
			return 1
		}
		rel, _ := filepath.Rel(a.out, p)
		m.Outputs[len(m.Outputs)-1].File = rel
	}
	if j.fig.on() {
		files, err := compareFigures(ctx, j, o, a.out, *a.threads)
		if err != nil {
			printError(err)
			return 1
		}
		for _, p := range files {
			if err := m.addOutput(p, "figure"); err != nil {
				printError(err)
				return 1
			}
			rel, _ := filepath.Rel(a.out, p)
			m.Outputs[len(m.Outputs)-1].File = rel
			fmt.Fprintln(os.Stderr, "图:", p)
		}
		m.Presentation["figure"] = j.fig.params()
	}
	mp := filepath.Join(a.out, "manifest.json")
	if err := m.write(mp); err != nil {
		printError(err)
		return 1
	}
	printCompareSummary(j, o)
	fmt.Fprintf(os.Stderr, "输出目录: %s（清单 manifest.json）\n完成，用时 %.2fs（%d 线程）\n", a.out, time.Since(t0).Seconds(), *a.threads)
	prof.report(os.Stderr, *a.threads)
	if o.Exceed != nil {
		return 1 // the results contradict the definition of the analysis
	}
	return 0
}

// bigRegions: above this many compared bases the per-base files are
// compressed and list only what changes, unless asked otherwise.
const bigRegions = 10_000_000

func runCompareJob(ctx context.Context, j *compareJob, out string, threads int) (*CompareOpts, error) {
	var total int64
	for _, r := range mergeRegions(j.regions) {
		total += r.End - r.Start
	}
	auto := func(v, small, large string) string {
		switch {
		case v != "auto" && v != "":
			return v
		case total > bigRegions:
			return large
		}
		return small
	}
	tracks, flips := auto(j.tracks, "all", "delta"), j.flips
	if flips == "auto" || flips == "" { // with long reads and a base-quality cutoff every third base starts a new run
		flips = "changes"
		if total <= 1_000_000 {
			flips = "all"
		}
	}
	gz := auto(j.gzip, "no", "yes") == "yes"
	o := &CompareOpts{File: j.bf, Regions: j.regions, Window: j.window, A: j.fa, B: j.fb, NameA: j.pa.String(), NameB: j.pb.String(),
		Thresholds: j.thr, Threads: threads, Tracks: tracks, OutDir: out, Gzip: j.gzip, RecordDigest: j.identity != "light",
		CheckLE: j.sensitivity != nil}
	if err := os.MkdirAll(out, 0o755); err != nil {
		return nil, err
	}
	if !j.legacy { // the engine and the files below decide alike
		o.Gzip = map[bool]string{true: "yes", false: "no"}[gz]
	}
	var closers []func() error
	if j.evidence {
		p := filepath.Join(out, "evidence.tsv")
		if gz {
			p += ".gz"
		}
		w, cl, err := createOut(p, !gz, threads)
		if err != nil {
			return nil, err
		}
		hw := newHashWriter(w)
		st := newStableHasher()
		setDigest(p, hw)
		setStable(p, st)
		bw := bufio.NewWriterSize(io.MultiWriter(hw, st), 1<<20)
		fmt.Fprintf(bw, "# %s compare evidence: all records whose counted bases differ between A and B (complete, not sampled)\n# A: %s\n# B: %s\n", headerTool, o.NameA, o.NameB)
		io.WriteString(bw, evidHeader)
		o.EvidOut = bw
		o.Outputs = append(o.Outputs, p)
		closers = append(closers, func() error {
			err := bw.Flush()
			if e := cl(); err == nil {
				err = e
			}
			return err
		})
	}
	var flipFiles []string
	if flips != "none" {
		o.FlipAll = flips == "all"
		files, err := openFlips(o, out, gz, j.annot)
		if err != nil {
			return nil, err
		}
		for _, f := range files {
			closers = append(closers, f.close)
			flipFiles = append(flipFiles, f.path)
		}
	}
	j.flips = flips // as resolved: recorded in the manifest
	err := Compare(ctx, o)
	for _, c := range closers {
		if e := c(); err == nil {
			err = e
		}
	}
	if err != nil {
		return nil, err
	}
	// outputs listed in a fixed order: tables, threshold intervals, tracks, evidence
	tables := []struct {
		name  string
		write func(path string) error
	}{{"intervals.tsv", func(p string) error { return writeIntervals(p, j, o) }}, {"reasons.tsv", func(p string) error { return writeReasons(p, o) }}}
	if !j.legacy {
		tables = append(tables, struct {
			name  string
			write func(path string) error
		}{"totals.tsv", func(p string) error { return writeTotals(p, o) }})
	}
	var files []string
	for _, t := range tables {
		p := filepath.Join(out, t.name)
		if err := t.write(p); err != nil {
			return nil, err
		}
		files = append(files, p)
	}
	o.Outputs = append(append(files, flipFiles...), o.Outputs...)
	return o, nil
}

func f3(v float64) string { return strconv.FormatFloat(v, 'f', 3, 64) }

func writeIntervals(path string, j *compareJob, o *CompareOpts) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	hw := newHashWriter(f)
	setDigest(path, hw)
	bw := bufio.NewWriterSize(hw, 1<<20)
	hdr := "#id\tregion_id\tname\tchrom\tstart\tend\tlength\tA_sum\tB_sum\tdelta_sum\tA_mean\tB_mean\tdelta_mean" +
		"\tA_only_bases\tB_only_bases\tcounting_bases\tcounting_deletion_bases\tcounting_quality_bases\tcounting_overlap_bases\tcounting_transfer_bases" +
		"\tA_cov1(%)\tB_cov1(%)\tA_median\tB_median\tA_p10\tB_p10\tA_p90\tB_p90\tA_max\tB_max"
	for _, t := range o.Thresholds {
		hdr += fmt.Sprintf("\tlost_%d\tgained_%d", t, t)
	}
	fmt.Fprintln(bw, hdr)
	err = formatRows(bw, len(o.Intervals), o.Threads, func(b []byte, i int) []byte {
		iv := o.Intervals[i]
		L := iv.End - iv.Start
		var cnt [nCauses]int64
		var cntSum int64
		for c := range cnt {
			cnt[c] = causeBases(iv.reasons, 1<<c)
			cntSum += cnt[c]
		}
		d := int64(iv.sumA) - int64(iv.sumB)
		b = strconv.AppendInt(b, int64(iv.ID), 10)
		b = append(appendInts(b, int64(iv.Region)), '\t')
		b = append(append(b, tsvSafe(iv.Name)...), '\t')
		b = append(b, o.File.Refs[iv.Tid].Name...)
		b = appendInts(b, iv.Start, iv.End, L, int64(iv.sumA), int64(iv.sumB), d)
		for _, x := range [...]int64{int64(iv.sumA), int64(iv.sumB), d} {
			b = appendFix(append(b, '\t'), float64(x)/float64(L), 3)
		}
		b = appendInts(b, iv.aOnly, iv.bOnly, cntSum, cnt[0], cnt[1], cnt[2], cnt[3])
		b = appendFix2(append(b, '\t'), 100*float64(iv.covA)/float64(L))
		b = appendFix2(append(b, '\t'), 100*float64(iv.covB)/float64(L))
		for _, p := range [...]float64{0.5, 0.1, 0.9} {
			b = appendInts(b, int64(quantileOf(iv.hA, p, L)), int64(quantileOf(iv.hB, p, L)))
		}
		b = appendInts(b, int64(iv.maxA), int64(iv.maxB))
		for k := range o.Thresholds {
			b = appendInts(b, iv.lost[k], iv.gained[k])
		}
		return append(b, '\n')
	})
	if e := bw.Flush(); err == nil {
		err = e
	}
	if err != nil {
		f.Close()
		return err
	}
	return f.Close()
}

// writeTotals writes the totals of a comparison twice, each with its
// denominator: by_row adds up the intervals as given (a base in two
// intervals counts twice), by_union counts every compared base once. The
// reason rows below count every record once over the union.
func writeTotals(path string, o *CompareOpts) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	hw := newHashWriter(f)
	setDigest(path, hw)
	bw := bufio.NewWriterSize(hw, 1<<16)
	fmt.Fprintln(bw, "# by_row: sum over the intervals as given (overlapping or repeated intervals count their bases again); by_union: every compared base once.")
	fmt.Fprintln(bw, "# length is the denominator of the means and percentages of its row; plus/minus = positions counted under A only / under B only.")
	hdr := "#basis\tn\tlength\tA_sum\tB_sum\tdelta_sum\tA_mean\tB_mean\tdelta_mean\tA_only_bases\tB_only_bases\tcounting_bases" +
		"\tcounting_deletion_bases\tcounting_quality_bases\tcounting_overlap_bases\tcounting_transfer_bases\tplus\tminus\tA_cov1(%)\tB_cov1(%)"
	for _, t := range o.Thresholds {
		hdr += fmt.Sprintf("\tlost_%d\tgained_%d", t, t)
	}
	fmt.Fprintln(bw, hdr)
	for _, x := range []struct {
		name string
		t    *cmpTotals
	}{{"by_row", &o.Rows}, {"by_union", &o.Union}} {
		t := x.t
		L := float64(max(t.Length, 1))
		d := int64(t.SumA) - int64(t.SumB)
		fmt.Fprintf(bw, "%s\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f", x.name, t.N, t.Length, t.SumA, t.SumB, d,
			f3(float64(t.SumA)/L), f3(float64(t.SumB)/L), f3(float64(d)/L), t.AOnly, t.BOnly, t.counting(),
			t.Cnt[0], t.Cnt[1], t.Cnt[2], t.Cnt[3], t.Plus, t.Minus, 100*float64(t.CovA)/L, 100*float64(t.CovB)/L)
		for k := range o.Thresholds {
			fmt.Fprintf(bw, "\t%d\t%d", t.Lost[k], t.Gained[k])
		}
		fmt.Fprintln(bw)
	}
	fmt.Fprintln(bw, "#reasons\tkind\treasons\trecords\tbases\tplus\tminus")
	for _, r := range reasonTable(o.Union.Reasons) {
		fmt.Fprintf(bw, "by_union\t%s\t%s\t%d\t%d\t%d\t%d\n", r.Kind, r.Reasons, r.Records, r.Bases, r.Plus, r.Minus)
	}
	if err := bw.Flush(); err != nil {
		f.Close()
		return err
	}
	return f.Close()
}

// writeReasons lists, per interval, the records and read-bases of every
// exclusive key: A_only / B_only by the other policy's failing conditions,
// counting by the causes of the difference; then auxiliary *_any rows with
// the totals of each single condition or cause.
func writeReasons(path string, o *CompareOpts) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	hw := newHashWriter(f)
	setDigest(path, hw)
	bw := bufio.NewWriterSize(hw, 1<<20)
	fmt.Fprintln(bw, "#id\tkind\treasons\trecords\tbases\tplus\tminus")
	fmt.Fprintln(bw, "# A_only/B_only: exclusive combinations of the other policy's failing conditions; counting: records counted by both policies whose counted positions differ, keyed by the causes present (count_deletions, base_quality, mate_overlap, mate_transfer).")
	fmt.Fprintln(bw, "# bases = read-bases (A_only: counted under A; B_only: counted under B; counting: plus - minus); plus/minus = positions counted under A only / under B only.")
	fmt.Fprintln(bw, "# *_any rows: totals per single condition (A_only_any, B_only_any; a record failing several is in several rows) or per cause (counting_any; records overlap, bases add up).")
	err = formatRows(bw, len(o.Intervals), o.Threads, func(b []byte, i int) []byte {
		iv := o.Intervals[i]
		for _, r := range reasonTable(iv.reasons) {
			b = append(strconv.AppendInt(b, int64(iv.ID), 10), '\t')
			b = append(append(b, r.Kind...), '\t')
			b = append(b, r.Reasons...)
			b = append(appendInts(b, int64(r.Records), int64(r.Bases), int64(r.Plus), int64(r.Minus)), '\n')
		}
		return b
	})
	if e := bw.Flush(); err == nil {
		err = e
	}
	if err != nil {
		f.Close()
		return err
	}
	return f.Close()
}

// reasonTable orders a reason map: exclusive rows (A_only, B_only,
// counting) by size, then the single-condition and single-cause totals.
func reasonTable(m map[uint64]*reasonAcc) []reasonRow {
	type row struct {
		kind int
		mask uint32
		a    reasonAcc
	}
	var rows, anys []row
	anyA := map[[2]int]*reasonAcc{}
	for k, a := range m {
		kind, mask := int(k>>32), uint32(k)
		if kind == kindCause {
			anys = append(anys, row{kind, mask, *a})
			continue
		}
		rows = append(rows, row{kind, mask, *a})
		if kind == kindAOnly || kind == kindBOnly {
			for bit := 0; bit < nReasons; bit++ {
				if mask&(1<<bit) != 0 {
					x := anyA[[2]int{kind, bit}]
					if x == nil {
						x = &reasonAcc{}
						anyA[[2]int{kind, bit}] = x
					}
					x.add(a)
				}
			}
		}
	}
	for k, x := range anyA {
		anys = append(anys, row{k[0], 1 << k[1], *x})
	}
	sort.Slice(rows, func(i, j int) bool {
		if rows[i].kind != rows[j].kind {
			return rows[i].kind < rows[j].kind
		}
		if a, b := abs64(rows[i].a.bases), abs64(rows[j].a.bases); a != b {
			return a > b
		}
		return rows[i].mask < rows[j].mask
	})
	sort.Slice(anys, func(i, j int) bool {
		if anys[i].kind != anys[j].kind {
			return anys[i].kind < anys[j].kind
		}
		return anys[i].mask < anys[j].mask
	})
	var out []reasonRow
	for _, r := range rows {
		out = append(out, reasonRow{Kind: classNames[r.kind], Reasons: keyName(r.kind, r.mask), Records: r.a.records,
			Bases: r.a.bases, Plus: r.a.plus, Minus: r.a.minus})
	}
	for _, r := range anys {
		kind := "counting_any"
		if r.kind != kindCause {
			kind = classNames[r.kind] + "_any"
		}
		out = append(out, reasonRow{Kind: kind, Reasons: keyName(r.kind, r.mask), Records: r.a.records,
			Bases: r.a.bases, Plus: r.a.plus, Minus: r.a.minus})
	}
	return out
}

func compareManifest(j *compareJob, o *CompareOpts, argv []string) *Manifest {
	m := newManifest("compare", argv)
	m.addInput(j.bf)
	m.Policies = map[string]Policy{"A": j.pa, "B": j.pb}
	var tids []int
	for i, r := range j.regions {
		m.Regions = append(m.Regions, regionInfo(j.bf, r, i+1))
		tids = append(tids, r.Tid)
	}
	m.useSeqs(j.bf, tids)
	in := &m.Inputs[0]
	in.Identity = j.identity
	if j.identity != "light" {
		in.Records = &recordsInfo{Scope: "参考跨度与比较区域相交的全部记录（含未通过规则的），按文件顺序", Count: o.RecCount, SHA256: o.RecSHA256}
	}
	if j.identity == "file" {
		if sum, _, err := fileSHA256(j.bf.Path); err == nil {
			in.FileSHA256 = sum
		}
	}
	m.Params = map[string]any{"window": j.window, "thresholds": j.thr, "tracks": o.Tracks, "evidence": j.evidence, "bed": j.bedPath, "flips": j.flips}
	if j.sensitivity != nil {
		m.Params["sensitivity"] = j.sensitivity
	}
	if j.annotPath != "" {
		m.addAnnotation(j.annotPath)
	}
	m.Presentation = map[string]any{"gzip": j.gzip, "zlevel": bgzfLevel, "threads": o.Threads,
		"note": "压缩、线程数等只影响文件字节和速度，不影响数值摘要（content_sha256 取自未压缩文本）"}
	m.Definitions = map[string]string{
		"delta":             "Δ(x) = D_A(x) − D_B(x)；区间差 delta_sum = Σ Δ(x)，单位 read-bases",
		"mean":              "区间深度和 / 区间长度（长度含零深度碱基）",
		"contribution":      "记录在规则 P 下的贡献 c_P = 计入的比对块（M/=/X 中碱基质量 ≥ 阈值的碱基；规则计入缺失时加上 CIGAR D）减去被扣除的配对重叠；不满足 P 的记录贡献为空",
		"mate_overlap":      "规则按配对重叠计一次时，重叠部分从文件中后出现的一端（起点较大；起点相同则为后一条记录）扣除，先出现的一端保留；只有先出现的一端满足该规则且在该处计入碱基时才扣除",
		"attribution":       "贡献在比较区域内不同的记录各属一类：A_only（A 计数而 B 排除，原因 = B 不满足的全部条件）、B_only（反之）、counting（两边都计数但计入的位置不同）。counting 的每个差异位置只有一个原因：记录自身的计入块不同处为 count_deletions（D 位置）或 base_quality（M/=/X 位置），其余为扣除的配对重叠不同：只有一套规则按重叠计一次为 mate_overlap，两套都按重叠计一次但重叠在两端之间转移为 mate_transfer；delta_sum = A_only_bases − B_only_bases + counting_bases",
		"gross":             "plus = 只在 A 下计入的位置数 |c_A ∖ c_B|，minus = 只在 B 下计入的位置数 |c_B ∖ c_A|；净值 = plus − minus",
		"quantiles":         "中位数、P10、P90 为最近秩（rank = ceil(p·L)），A、B 各自由逐碱基深度独立计算，不由原因相加",
		"thresholds":        "lost_T = A≥T 且 B<T 的碱基数；gained_T = B≥T 且 A<T 的碱基数",
		"threshold_states":  "threshold_T.bed 把比较区域的并集按每个碱基的状态连成区间：newly_below（A≥T 且 B<T）、newly_above（B≥T 且 A<T）、always_low（两边都 <T，包括两边都为 0）、always_sufficient（两边都 ≥T）；newly_below 的总长 = by_union 的 lost_T",
		"denominators":      "summary.by_row 按输入行累计（重叠或重复的区间会重复计入，分母为各行长度之和），summary.by_union 按并集去重（每个碱基只计一次，分母为并集长度）；summary 顶层的合计沿用按行累计",
		"counts":            "reads 与不可判断 reads 的计数：从记录起点到该规则下最后一个计入碱基的范围与比较区域的并集相交的记录，每条只计一次；区间之间的空隙不计入",
		"coverage":          "A_cov1(%)、B_cov1(%) = 深度 ≥1 的碱基占区间长度的百分比",
		"record_id":         "evidence 中的 record_id 为记录在 BAM 中的 BGZF 虚拟偏移（v:十六进制），同一文件内唯一，文件重新压缩后会改变；mate_record 为扣除重叠的另一端的 record_id",
		"record_key":        "evidence 中的 record_key = 记录 11 个 SAM 必需字段（QNAME…QUAL，samtools view 的写法，制表符连接）的 SHA-256 前 16 位十六进制，不随文件压缩方式改变，可区分同名 reads 的主/补充比对",
		"stable_sha256":     "evidence 去掉 record_id、mate_record 两列（与 BGZF 布局绑定）后的内容摘要；同一批记录从重新压缩的 BAM 读出时不变",
		"records_digest":    "inputs[].records.sha256 = 每条记录（block_size 之后的全部字节）的 SHA-256 依文件顺序连接后的 SHA-256；不受 BGZF 分块、压缩等级和索引影响",
		"mate_pairs":        "配对两端按读组（文件有多个 @RG 时）与 read 名配对，并要求 read 端不同、位置互相指向",
		"undetermined":      "MAPQ=255 视为不可用；设置 MAPQ 门槛时按规则 mapq255 处理；一致度无法计算时按 identity_unknown 处理；设置碱基质量门槛时没有碱基质量（QUAL 为 *）的记录按 base_quality_unknown 处理；三类在其余条件都满足时计数（counts），无论保留或去除",
		"identity_rounding": "一致度阈值含等号；由 NM 或 =/X 计算的一致度为精确比值，直接比较；由 de 标签（32 位浮点）得到的 1 − de 允许 1e-6 的舍入容差",
		"missing_reference": "样本缺少参考序列时不参与比较（区域解析失败），参考内零覆盖记为 0",
	}
	for k, v := range caseDefinitions() {
		m.Definitions[k] = v
	}
	m.Counts = map[string]uint64{"A_reads": uint64(o.Reads[0]), "B_reads": uint64(o.Reads[1]),
		"A_identity_unknown": uint64(o.Undet[0].identity), "A_mapq255": uint64(o.Undet[0].mapq255),
		"A_base_quality_unknown": uint64(o.Undet[0].qual), "B_identity_unknown": uint64(o.Undet[1].identity),
		"B_mapq255": uint64(o.Undet[1].mapq255), "B_base_quality_unknown": uint64(o.Undet[1].qual), "evidence_records": uint64(o.EvidTotal)}
	m.Summary = compareSummary(o)
	return m
}

// compareSummary totals the comparison. The top-level sums add up the
// intervals as given; by_row and by_union state their denominators.
func compareSummary(o *CompareOpts) map[string]any {
	put := func(sm map[string]any, t *cmpTotals) {
		sm["A_sum"], sm["B_sum"], sm["delta_sum"] = t.SumA, t.SumB, int64(t.SumA)-int64(t.SumB)
		sm["A_only_bases"], sm["B_only_bases"], sm["counting_bases"] = t.AOnly, t.BOnly, t.counting()
		sm["counting_deletion_bases"], sm["counting_quality_bases"] = t.Cnt[0], t.Cnt[1]
		sm["counting_overlap_bases"], sm["counting_transfer_bases"] = t.Cnt[2], t.Cnt[3]
		for k, T := range o.Thresholds {
			sm[fmt.Sprintf("lost_%d", T)] = t.Lost[k]
			sm[fmt.Sprintf("gained_%d", T)] = t.Gained[k]
		}
	}
	full := func(t *cmpTotals, unit string) map[string]any {
		L := float64(max(t.Length, 1))
		sm := map[string]any{unit: t.N, "length": t.Length, "A_mean": round3(float64(t.SumA) / L), "B_mean": round3(float64(t.SumB) / L),
			"plus": t.Plus, "minus": t.Minus}
		put(sm, t)
		return sm
	}
	sm := map[string]any{"intervals": len(o.Intervals), "evidence_records": o.EvidTotal,
		"by_row": full(&o.Rows, "intervals"), "by_union": full(&o.Union, "regions")}
	put(sm, &o.Rows)
	if o.CheckLE {
		chk := map[string]any{"rule": "逐位点检查 B ≤ A", "positions_B_gt_A": o.ExceedN}
		if e := o.Exceed; e != nil {
			chk["first"] = map[string]any{"chrom": o.File.Refs[e.Tid].Name, "pos": e.Pos + 1, "A": e.A, "B": e.B}
		}
		sm["sensitivity_check"] = chk
	}
	return sm
}

func round3(v float64) float64 { return math.Round(v*1000) / 1000 }

func printCompareSummary(j *compareJob, o *CompareOpts) {
	t := &o.Rows
	fmt.Fprintf(os.Stderr, "A (%s): %d read-bases；B (%s): %d read-bases；差 %d（只在 A %d，只在 B %d）\n",
		j.pa.String(), t.SumA, j.pb.String(), t.SumB, int64(t.SumA)-int64(t.SumB), t.AOnly, t.BOnly)
	for k, T := range o.Thresholds {
		fmt.Fprintf(os.Stderr, "阈值 %d×: %d 个碱基 A≥%d 而 B<%d，%d 个碱基 B≥%d 而 A<%d\n", T, t.Lost[k], T, T, t.Gained[k], T, T)
	}
	if t.Cnt != [nCauses]int64{} {
		fmt.Fprintf(os.Stderr, "计数方式差 %d（缺失 %d，碱基质量 %d，配对重叠 %d，重叠转移 %d）\n", t.counting(), t.Cnt[0], t.Cnt[1], t.Cnt[2], t.Cnt[3])
	}
	if u := &o.Union; u.Length != t.Length {
		fmt.Fprintf(os.Stderr, "以上按输入行累计，分母 %d bp（区间有重叠，重叠处重复计入）。按并集去重，分母 %d bp：A %d，B %d，差 %d",
			t.Length, u.Length, u.SumA, u.SumB, int64(u.SumA)-int64(u.SumB))
		for k, T := range o.Thresholds {
			fmt.Fprintf(os.Stderr, "，%d× 下穿 %d、上穿 %d", T, u.Lost[k], u.Gained[k])
		}
		fmt.Fprintln(os.Stderr)
	}
	if o.CheckLE {
		if e := o.Exceed; e == nil {
			fmt.Fprintf(os.Stderr, "敏感性：去除不可判断的 reads（%s）后逐位点检查 %d bp，深度处处不增（B ≤ A），上面的下穿碱基即结论依赖这些 reads 的位置\n",
				strings.Join(append(append([]string(nil), j.sensitivity.Dropped...), j.sensitivity.AlreadyOff...), "、"), o.Union.Length)
		} else {
			fmt.Fprintf(os.Stderr, "错误：敏感性比较中有 %d 个位置 B > A，第一个在 %s:%d（A %d×，B %d×）。去除 reads 不应使深度增加，请报告此问题\n",
				o.ExceedN, o.File.Refs[e.Tid].Name, e.Pos+1, e.A, e.B)
		}
	}
	for i, n := range []string{"A", "B"} {
		u := o.Undet[i]
		if u.identity > 0 || u.mapq255 > 0 || u.qual > 0 {
			fmt.Fprintf(os.Stderr, "规则 %s: %d 条 reads 一致度无法计算，%d 条 MAPQ=255，%d 条没有碱基质量（已按规则处理并计入清单）\n",
				n, u.identity, u.mapq255, u.qual)
		}
	}
}

// ---------------------------------------------------------------- evidence

func runEvidence(args []string) int {
	fs := flag.NewFlagSet("evidence", flag.ExitOnError)
	man := fs.String("manifest", "", "compare 生成的 manifest.json")
	out := fs.String("o", "", "输出文件（.gz 结尾则 BGZF 压缩）；默认标准输出")
	fs.StringVar(out, "out", "", "同 -o")
	var regs multiFlag
	fs.Var(&regs, "R", "只回读此候选区间（可多次；默认为清单中的全部区域）")
	fs.Var(&regs, "region", "同 -R")
	addRefFlag(fs)
	threads := addThreadsFlag(fs)
	addIndexFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace evidence -manifest review/manifest.json [-R chr1:102,001-103,000] [-o evidence.tsv.gz]")
		fmt.Fprintln(os.Stderr, "按清单中的输入和两套规则，回读候选区间，列出两套规则计数不同的全部记录（全量，不抽样）。")
		fs.PrintDefaults()
	}
	localize(fs, "evidence")
	fs.Parse(args)
	if *man == "" {
		fs.Usage()
		return 2
	}
	if err := useThreads(threads); err != nil {
		printError(err)
		return 2
	}
	m, err := readManifest(*man)
	if err != nil {
		printError(err)
		return 2
	}
	bf, fa, fb, err := openFromManifest(m, *threads)
	if err != nil {
		printError(err)
		return 1
	}
	defer bf.Close()
	var regions []Region
	for _, rs := range regs {
		for _, r := range splitRegionList(rs) {
			if strings.TrimSpace(r) == "" {
				continue
			}
			reg, err := bf.ParseRegion(r)
			if err != nil {
				printError(err)
				return 2
			}
			reg.Name = strings.TrimSpace(r)
			regions = append(regions, reg)
		}
	}
	if len(regions) == 0 {
		for _, r := range m.Regions {
			tid, ok := bf.RefID(r.Chrom)
			if !ok {
				fmt.Fprintf(os.Stderr, "错误: 输入文件中没有 %s\n", r.Chrom)
				return 1
			}
			regions = append(regions, Region{Tid: tid, Start: r.Start, End: r.End, Name: r.Name})
		}
	}
	var w io.Writer = textOut
	var closeFn func() error
	if *out != "" {
		gz := strings.HasSuffix(*out, ".gz")
		ww, cl, err := createOut(*out, !gz, *threads)
		if err != nil {
			printError(err)
			return 1
		}
		w, closeFn = ww, cl
	}
	bw := bufio.NewWriterSize(w, 1<<20)
	pa, pb := m.Policies["A"], m.Policies["B"]
	fmt.Fprintf(bw, "# %s evidence (complete, not sampled) from %s\n# A: %s\n# B: %s\n", toolName, *man, pa.String(), pb.String())
	io.WriteString(bw, evidHeader)
	ctx, cancel := signalContext()
	defer cancel()
	o := &CompareOpts{File: bf, Regions: regions, A: fa, B: fb, NameA: pa.String(), NameB: pb.String(), Threads: *threads, Tracks: "none", EvidOut: bw}
	err = Compare(ctx, o)
	if e := bw.Flush(); err == nil {
		err = e
	}
	if closeFn != nil {
		if e := closeFn(); err == nil {
			err = e
		}
	}
	if err != nil {
		printError(err)
		return 1
	}
	fmt.Fprintf(os.Stderr, "%d 条记录在两套规则下计数不同\n", o.EvidTotal)
	return 0
}

// openFromManifest opens the manifest's BAM, warns about changed inputs and
// returns the two policies' filters.
func openFromManifest(m *Manifest, threads int) (*BamFile, Filter, Filter, error) {
	if len(m.Inputs) == 0 {
		return nil, Filter{}, Filter{}, errors.New("清单中没有输入文件")
	}
	path := m.Inputs[0].AbsPath
	if _, err := os.Stat(path); err != nil {
		path = m.Inputs[0].Path
	}
	m.useReference()
	bf, err := OpenBam(path)
	if err != nil {
		return nil, Filter{}, Filter{}, err
	}
	for _, d := range checkInputs(m, []*BamFile{bf}) {
		fmt.Fprintln(os.Stderr, "警告:", d)
	}
	ctx, cancel := signalContext()
	defer cancel()
	if err := ensureIndex(ctx, bf, threads, true); err != nil {
		bf.Close()
		return nil, Filter{}, Filter{}, err
	}
	pa, okA := m.Policies["A"]
	pb, okB := m.Policies["B"]
	if !okA || !okB {
		bf.Close()
		return nil, Filter{}, Filter{}, errors.New("清单中没有规则 A 和 B（不是 compare 的清单）")
	}
	fa, err := pa.Filter()
	if err != nil {
		bf.Close()
		return nil, Filter{}, Filter{}, err
	}
	fb, err := pb.Filter()
	if err != nil {
		bf.Close()
		return nil, Filter{}, Filter{}, err
	}
	return bf, fa, fb, nil
}

// ---------------------------------------------------------------- replay

// Verdicts of a replay, each on its own: whether the records are the same,
// whether the compressed file is the same to the byte, and whether the
// recomputed outputs are. The same records may sit in a recompressed file.
type replayReport struct {
	Manifest     string   `json:"manifest"`
	MadeBy       string   `json:"made_by"`
	ReplayedBy   string   `json:"replayed_by"`
	Records      string   `json:"record_content"` // same | different | unchecked
	FileBytes    string   `json:"file_bytes"`     // same | different | unchecked
	Outputs      string   `json:"outputs"`        // same | different | total_only
	Presentation string   `json:"presentation"`   // same | different | not_compared
	Identity     bool     `json:"input_verified"`
	Exit         int      `json:"exit_code"`
	Notes        []string `json:"notes,omitempty"`
}

var verdictZh = map[string]string{"same": "相同", "different": "不同", "unchecked": "未核对", "total_only": "仅总差", "not_compared": "不参与核对"}

func (r *replayReport) line(what, verdict, detail string) {
	fmt.Fprintf(os.Stderr, "  %s  %s  %s\n", what, verdictZh[verdict], detail)
	r.Notes = append(r.Notes, what+" "+verdictZh[verdict]+": "+detail)
}

func runReplay(args []string) int {
	fs := flag.NewFlagSet("replay", flag.ExitOnError)
	man := fs.String("manifest", "", "compare 或查看器导出的 manifest.json（deptrace、bamdepth 时期的旧清单也可以）")
	out := fs.String("o", "", "复算输出目录（默认为清单所在目录下的 replay/）")
	fs.StringVar(out, "out", "", "同 -o")
	in := fs.String("i", "", "输入文件的新位置（默认用清单记录的路径）")
	gff := fs.String("g", "", "注释文件的新位置（默认用清单记录的路径）")
	addRefFlag(fs)
	threads := addThreadsFlag(fs)
	addIndexFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, `用法: depthtrace replay -manifest review/manifest.json [-o replay/]

按清单中的输入、规则（含默认值）、区域（含名称和顺序）和参数重新计算，分项报告：
  记录内容  比较区域内的比对记录是否相同（清单有记录摘要或文件摘要时核对）
  文件字节  输入文件是否逐字节相同（重新压缩后字节不同而记录内容相同）
  输出结果  每个输出文件未压缩文本的 SHA-256；证据另核对去掉 record_id/mate_record 的稳定摘要
  呈现配置  压缩方式、线程数、查看器视图、图等，只报告，不参与核对
退出码: 0 = 输出结果相同，且输入核验通过（记录内容相同，或轻量指纹全部一致）；1 = 输出结果不同；
       3 = 输出结果相同但输入未能核验（例如修改时间改变而清单只有轻量指纹），或清单只记录了总差（旧版查看器清单）。
同样的结论写入输出目录的 replay_report.json。`)
		fs.PrintDefaults()
	}
	localize(fs, "replay")
	fs.Parse(args)
	if *man == "" {
		fs.Usage()
		return 2
	}
	m, err := readManifest(*man)
	if err != nil {
		printError(err)
		return 2
	}
	mode, _ := m.Params["mode"].(string)
	if mode == "" {
		_, okA := m.Policies["A"]
		_, okB := m.Policies["B"]
		if okA && okB {
			mode = "compare"
		}
	}
	if !contains([]string{"compare", "scan", "cohort", "bamdiff"}, mode) || len(m.Inputs) == 0 {
		fmt.Fprintln(os.Stderr, "错误: 这份清单不能复算（支持 compare、scan、cohort、bamdiff 和查看器导出的清单）")
		return 2
	}
	if *out == "" {
		*out = filepath.Join(filepath.Dir(*man), "replay")
	}
	a, err := argsFromManifest(m)
	if err != nil {
		printError(err)
		return 2
	}
	*a.threads = *threads
	a.out = *out
	if *in != "" {
		if len(m.Inputs) > 1 {
			fmt.Fprintln(os.Stderr, "错误: 清单有多个输入文件，不能用 -i 改位置；请改清单中的 inputs[].path 或在原目录运行")
			return 2
		}
		a.in = *in
	}
	if *gff != "" {
		a.gff = *gff
	}
	if a.gff != "" {
		if _, err := os.Stat(a.gff); err != nil {
			fmt.Fprintf(os.Stderr, "错误: 清单用到的注释文件不存在: %s（用 -g 指定它现在的位置）\n", a.gff)
			return 2
		}
	}
	fmt.Fprintf(os.Stderr, "复算 %s → %s\n", *man, *out)
	if m.Tool.Name != "" && m.Tool.Name != toolName {
		fmt.Fprintf(os.Stderr, "清单由 %s %s 生成（%s 的旧名），按原来的输出格式复算\n", m.Tool.Name, m.Tool.Version, toolName)
		headerTool = m.Tool.Name // the comment lines are part of the digests
	}
	if w := staleSensitivity(m); w != "" {
		fmt.Fprintln(os.Stderr, "注意:", w)
	}
	if code := rerun(m, mode, a, *man); code != 0 {
		return code
	}
	nm, err := readManifest(filepath.Join(*out, "manifest.json"))
	if err != nil {
		printError(err)
		return 1
	}
	fmt.Fprintln(os.Stderr, "\n复算报告")
	r := &replayReport{Manifest: *man, MadeBy: m.Tool.Name + " " + m.Tool.Version, ReplayedBy: nm.Tool.Name + " " + nm.Tool.Version}
	reportIdentity(r, m, nm)
	reportNumbers(r, m, nm)
	reportPresentation(r, m, nm)
	if nm.Tool.Contract != m.Tool.Contract {
		n := fmt.Sprintf("计数规则版本不同（%s → %s）", m.Tool.Contract, nm.Tool.Contract)
		fmt.Fprintln(os.Stderr, "注意:", n)
		r.Notes = append(r.Notes, n)
	}
	switch {
	case r.Outputs == "different":
		fmt.Fprintln(os.Stderr, "结论: 复算结果与清单不一致")
		r.Exit = 1
	case r.Outputs == "total_only":
		fmt.Fprintln(os.Stderr, "结论: 只核对了总差，不能作为完整核验（请用新版重新导出清单）")
		r.Exit = 3
	case !r.Identity:
		fmt.Fprintln(os.Stderr, "结论: 输出结果相同，但输入未能核验")
		r.Exit = 3
	case r.Records == "same":
		fmt.Fprintln(os.Stderr, "结论: 复算结果与清单完全一致，记录内容已核验")
	default:
		fmt.Fprintln(os.Stderr, "结论: 复算结果与清单完全一致，输入的轻量指纹一致")
	}
	if data, err := json.MarshalIndent(r, "", "  "); err == nil {
		os.WriteFile(filepath.Join(*out, "replay_report.json"), append(data, '\n'), 0o644)
	}
	return r.Exit
}

// rerun repeats the run of a manifest into a.out.
func rerun(m *Manifest, mode string, a *compareArgs, man string) int {
	argv := append([]string{toolName}, os.Args[1:]...)
	if mode == "compare" {
		return compareMain(a, argv, man)
	}
	fail := func(code int, err error) int {
		printError(err)
		return code
	}
	if err := useThreads(a.threads); err != nil {
		return fail(2, err)
	}
	ctx, cancel := signalContext()
	defer cancel()
	var an *Annotation
	if m.Annotation != nil {
		var err error
		if an, err = LoadAnnotation(a.gff, nil); err != nil {
			return fail(1, fmt.Errorf("读取注释失败: %w", err))
		}
	}
	if mode == "cohort" {
		j, err := cohortFromManifest(m, an)
		if err != nil {
			return fail(1, err)
		}
		j.argv, j.replayOf = argv, man
		return j.main(ctx, a.out, *a.threads)
	}
	if mode == "bamdiff" {
		j, err := bamdiffFromManifest(ctx, m, an, *a.threads)
		if err != nil {
			return fail(1, err)
		}
		defer j.close()
		j.argv, j.replayOf = argv, man
		return j.main(ctx, a.out, *a.threads)
	}
	bf, err := OpenBam(a.in)
	if err != nil {
		return fail(1, err)
	}
	defer bf.Close()
	if err := ensureIndex(ctx, bf, *a.threads, true); err != nil {
		return fail(1, err)
	}
	j, err := scanFromManifest(m, bf, an)
	if err != nil {
		return fail(1, err)
	}
	j.argv, j.replayOf = argv, man
	return j.main(ctx, a.out, *a.threads)
}

// argsFromManifest turns a manifest back into the arguments of the run.
// Rules and regions are taken over as recorded, not re-parsed from text: a
// region without a name stays without one, and any name stays as it was.
func argsFromManifest(m *Manifest) (*compareArgs, error) {
	a := &compareArgs{from: m}
	pfs := flag.NewFlagSet("replay-args", flag.ContinueOnError)
	ref := inputRefPath
	addCompareFlags(pfs, a, true) // sets the options to their defaults
	inputRefPath = ref
	m.useReference()
	in0 := m.Inputs[0]
	a.in = in0.AbsPath
	if _, err := os.Stat(a.in); err != nil {
		a.in = in0.Path
	}
	if v, ok := m.Params["window"].(float64); ok {
		a.window = int64(v)
	}
	if th, ok := m.Params["thresholds"].([]any); ok {
		var s []string
		for _, x := range th {
			if v, ok := x.(float64); ok {
				s = append(s, strconv.Itoa(int(v)))
			}
		}
		a.thr = strings.Join(s, ",")
	}
	str := func(k string, dst *string) {
		if v, ok := m.Params[k].(string); ok {
			*dst = v
		}
	}
	str("tracks", &a.tracks)
	str("bed", &a.bed)
	a.flips = "none" // manifests before /3 have no threshold intervals
	str("flips", &a.flips)
	for _, src := range []map[string]any{m.Params, m.Presentation} { // gzip: presentation since manifest/2
		if v, ok := src["gzip"].(string); ok {
			a.gzip = v
		}
		if v, ok := src["zlevel"].(float64); ok {
			*a.zlevel = int(v)
		}
	}
	if v, ok := m.Params["evidence"].(bool); ok {
		a.evidence = v
	}
	if m.Annotation != nil {
		a.gff = m.Annotation.AbsPath
		if _, err := os.Stat(a.gff); err != nil {
			a.gff = m.Annotation.Path
		}
	}
	a.identity = in0.Identity
	switch {
	case in0.FileSHA256 != "":
		a.identity = "file"
	case in0.Records != nil:
		a.identity = "records"
	case a.identity == "":
		a.identity = "light"
	}
	return a, nil
}

// sensitivity returns how rule B was derived, if the manifest is one of a
// sensitivity analysis (before /3 it only held a remark).
func (m *Manifest) sensitivity() *sensitivityInfo {
	v, ok := m.Params["sensitivity"]
	if !ok {
		return nil
	}
	info := &sensitivityInfo{Rule: "B = A，但去除不可判断的 reads", Dropped: []string{}}
	if x, ok := v.(map[string]any); ok {
		data, _ := json.Marshal(x)
		json.Unmarshal(data, info)
		return info
	}
	a, b := m.Policies["A"], m.Policies["B"]
	if fa, err := a.Filter(); err == nil {
		_, _, info.MinMapQ = fa.flagsAndMapQ()
	}
	for _, x := range [][3]string{{"mapq255", a.MapQ255, b.MapQ255}, {"identity_unknown", a.IdentityUnknown, b.IdentityUnknown},
		{"base_quality_unknown", a.BaseQualUnknown, b.BaseQualUnknown}} {
		if x[2] == "drop" {
			info.Dropped = append(info.Dropped, x[0])
		}
	}
	return info
}

// staleSensitivity warns when a sensitivity manifest was made by a release
// that left out a threshold in effect: with unique alignments and no
// explicit MAPQ threshold, rule B kept the reads with MAPQ 255.
func staleSensitivity(m *Manifest) string {
	if m.sensitivity() == nil {
		return ""
	}
	want, _, err := sensitivityPolicy(m.Policies["A"])
	if err != nil {
		return ""
	}
	b := m.Policies["B"]
	if want.MapQ255 == b.MapQ255 && want.IdentityUnknown == b.IdentityUnknown && want.BaseQualUnknown == b.BaseQualUnknown {
		return ""
	}
	return fmt.Sprintf("这份敏感性清单的规则 B 没有去除全部不可判断的 reads（%s %s 在唯一比对模式下漏掉 MAPQ=255）。复算仍按清单原样进行；要得到完整的敏感性结论，请用 compare -sensitivity 重新分析",
		m.Tool.Name, m.Tool.Version)
}

// inputCheck is what a replay finds out about one input file: the records
// (their digest), the file (its SHA-256), and, when the manifest holds
// neither, the light fingerprints.
type inputCheck struct {
	records, bytes         string // same | different | unchecked
	recordsNote, bytesNote string
	verified               bool
}

func checkInput(in, cur inputInfo, sameRefs bool) (c inputCheck) {
	var notes []string
	refOK := sameRefs
	if !refOK {
		notes = append(notes, "@SQ 名称、长度或 M5 不同")
	}
	header := cur.HeaderSHA256 == in.HeaderSHA256
	if !header && refOK {
		if strings.Join(in.Samples, ",") == strings.Join(cur.Samples, ",") && in.ReadGroups == cur.ReadGroups {
			notes = append(notes, "头部文字不同，但参考序列、样本和读组数相同（例如重新压缩时加了 @PG 行）")
		} else {
			refOK = false
			notes = append(notes, "头部的样本或读组不同")
		}
	}
	fileSame := in.FileSHA256 != "" && cur.FileSHA256 == in.FileSHA256
	switch {
	case in.Format != cur.Format:
		name := func(s string) string {
			if s == "" {
				return "BAM"
			}
			return s
		}
		c.records, c.recordsNote = "unchecked", fmt.Sprintf("文件格式不同（%s → %s），记录摘要不能直接比较", name(in.Format), name(cur.Format))
	case in.Records != nil && cur.Records != nil && cur.Records.SHA256 == in.Records.SHA256 && cur.Records.Count == in.Records.Count:
		c.records, c.recordsNote = "same", fmt.Sprintf("比较区域内 %d 条记录的摘要一致", cur.Records.Count)
	case in.Records != nil && cur.Records != nil:
		c.records, c.recordsNote = "different", fmt.Sprintf("比较区域内的记录不同（%d → %d 条）", in.Records.Count, cur.Records.Count)
	case fileSame:
		c.records, c.recordsNote = "same", "文件逐字节相同"
	default:
		c.records, c.recordsNote = "unchecked", "清单没有记录摘要（compare 时加 -identity records 可以核对）"
	}
	if len(notes) > 0 {
		c.recordsNote += "；" + strings.Join(notes, "；")
	}
	light := cur.Size == in.Size && cur.Mtime == in.Mtime && header && refOK &&
		(in.Index == nil || cur.Index == nil || in.Index.SHA256 == cur.Index.SHA256)
	switch {
	case fileSame:
		c.bytes, c.bytesNote = "same", "SHA-256 一致"
	case in.FileSHA256 != "" && cur.FileSHA256 != "":
		c.bytes, c.bytesNote = "different", "SHA-256 不同"
		if c.records == "same" {
			c.bytesNote += "（重新压缩或重新分块，记录内容没有变）"
		}
	case cur.Size != in.Size:
		c.bytes, c.bytesNote = "different", fmt.Sprintf("文件大小不同（%d → %d 字节）", in.Size, cur.Size)
	case light:
		c.bytes, c.bytesNote = "unchecked", "清单没有文件 SHA-256；轻量指纹一致（大小、修改时间、头部、索引）"
	default:
		var d []string
		if cur.Mtime != in.Mtime {
			d = append(d, fmt.Sprintf("修改时间不同（%s → %s）", in.Mtime, cur.Mtime))
		}
		if in.Index != nil && cur.Index != nil && in.Index.SHA256 != cur.Index.SHA256 {
			d = append(d, "索引文件不同")
		}
		if !header {
			d = append(d, "头部不同")
		}
		c.bytes, c.bytesNote = "unchecked", "清单没有文件 SHA-256；"+strings.Join(d, "，")
	}
	c.verified = refOK && (c.records == "same" || c.records == "unchecked" && light)
	return c
}

// reportIdentity compares the inputs recorded in a manifest with the files
// now read. Of many inputs, those that are not verified are listed.
func reportIdentity(r *replayReport, m, nm *Manifest) {
	r.Identity = true
	var all []inputCheck
	for i, in := range m.Inputs {
		var cur inputInfo
		if i < len(nm.Inputs) {
			cur = nm.Inputs[i]
		}
		refs := i > 0 || m.Reference == nil || nm.Reference == nil || m.Reference.SQSHA256 == nm.Reference.SQSHA256
		if i > 0 || len(m.Inputs) > 1 { // the header digest covers the references of each file
			refs = refs || cur.HeaderSHA256 == in.HeaderSHA256
		}
		c := checkInput(in, cur, refs)
		all = append(all, c)
		r.Identity = r.Identity && c.verified
	}
	sum := func(get func(c *inputCheck) (string, string)) (string, string) {
		if len(all) == 1 {
			return get(&all[0])
		}
		n := map[string]int{}
		for i := range all {
			v, _ := get(&all[i])
			n[v]++
		}
		v := "same"
		if n["unchecked"] > 0 {
			v = "unchecked"
		}
		if n["different"] > 0 {
			v = "different"
		}
		return v, fmt.Sprintf("%d 个输入文件: 相同 %d，不同 %d，未核对 %d", len(all), n["same"], n["different"], n["unchecked"])
	}
	var note string
	r.Records, note = sum(func(c *inputCheck) (string, string) { return c.records, c.recordsNote })
	r.line("记录内容", r.Records, note)
	r.FileBytes, note = sum(func(c *inputCheck) (string, string) { return c.bytes, c.bytesNote })
	r.line("文件字节", r.FileBytes, note)
	if len(all) > 1 {
		for i, c := range all {
			if !c.verified {
				l := fmt.Sprintf("    %s: 记录内容 %s（%s）；文件字节 %s（%s）", m.Inputs[i].Path, verdictZh[c.records], c.recordsNote, verdictZh[c.bytes], c.bytesNote)
				fmt.Fprintln(os.Stderr, l)
				r.Notes = append(r.Notes, l)
			}
		}
	}
	if m.Annotation != nil && nm.Annotation != nil && m.Annotation.SHA256 != nm.Annotation.SHA256 {
		l := "    注释文件的内容已改变: " + nm.Annotation.Path
		fmt.Fprintln(os.Stderr, l)
		r.Notes = append(r.Notes, l)
	}
}

// reportNumbers compares the output digests. Manifests without digests
// (viewer manifests before 2.1) only allow the total difference to be
// compared; outputs that the older release did not write are listed, not
// judged; figures are presentation.
func reportNumbers(r *replayReport, m, nm *Manifest) {
	if len(m.Outputs) == 0 {
		r.Outputs = "total_only"
		if fmt.Sprint(m.Summary["delta_sum"]) != fmt.Sprint(nm.Summary["delta_sum"]) {
			r.Outputs = "different"
		}
		r.line("输出结果", r.Outputs, fmt.Sprintf("清单没有输出摘要（旧版查看器清单）：delta_sum 原 %v，现 %v", m.Summary["delta_sum"], nm.Summary["delta_sum"]))
		return
	}
	old := map[string]outputInfo{}
	figs := 0
	for _, x := range m.Outputs {
		if x.Kind == "figure" {
			figs++
			continue
		}
		old[x.File] = x
	}
	older := m.Format != manifestFormat
	ok, n := true, 0
	var lines []string
	add := func(verdict, format string, args ...any) {
		lines = append(lines, "    "+verdict+"  "+fmt.Sprintf(format, args...))
	}
	for _, x := range nm.Outputs {
		if x.Kind == "figure" {
			continue
		}
		o, found := old[x.File]
		switch {
		case !found && older:
			add("新增", "%s（旧版没有这个文件，不参与核对）", x.File)
			continue
		case !found:
			add("新增", "%s", x.File)
			ok = false
		case o.ContentSHA256 == x.ContentSHA256:
			add("一致", "%s（%d 行）", x.File, x.Lines)
		case o.StableSHA256 != "" && o.StableSHA256 == x.StableSHA256:
			add("一致", "%s（%d 行；record_id 随 BGZF 偏移改变，其余各列相同）", x.File, x.Lines)
		default:
			add("不同", "%s（原 %d 行，现 %d 行）", x.File, o.Lines, x.Lines)
			ok = false
		}
		n++
		delete(old, x.File)
	}
	for _, x := range m.Outputs {
		if _, left := old[x.File]; left {
			add("缺少", "%s", x.File)
			ok = false
		}
	}
	r.Outputs = "different"
	detail := "有输出文件的内容摘要不同"
	if ok {
		r.Outputs, detail = "same", fmt.Sprintf("%d 个输出文件的内容摘要全部一致", n)
	}
	if figs > 0 {
		detail += fmt.Sprintf("（%d 个图和绘图数值表不参与核对）", figs)
	}
	r.line("输出结果", r.Outputs, detail)
	for _, l := range lines {
		fmt.Fprintln(os.Stderr, l)
	}
	r.Notes = append(r.Notes, lines...)
}

// reportPresentation lists how the two runs were computed or shown; it does
// not take part in the verdict.
func reportPresentation(r *replayReport, m, nm *Manifest) {
	if src, _ := m.Presentation["source"].(string); src == "viewer" {
		r.Presentation = "not_compared"
		r.line("呈现配置", r.Presentation, fmt.Sprintf("原结果来自查看器（视图 %v，bin %v，宽 %v 像素）；复算为命令行无损输出",
			m.Presentation["view"], m.Presentation["bin"], m.Presentation["px"]))
		return
	}
	var diff []string
	for _, k := range []string{"gzip", "zlevel"} {
		if a, b := fmt.Sprint(m.Presentation[k]), fmt.Sprint(nm.Presentation[k]); a != b {
			diff = append(diff, fmt.Sprintf("%s %s → %s", k, a, b))
		}
	}
	if len(diff) == 0 {
		r.Presentation = "same"
		r.line("呈现配置", r.Presentation, fmt.Sprintf("压缩 %v，级别 %v（线程数 %v → %v 不影响结果）",
			nm.Presentation["gzip"], nm.Presentation["zlevel"], m.Presentation["threads"], nm.Presentation["threads"]))
		return
	}
	r.Presentation = "different"
	r.line("呈现配置", r.Presentation, strings.Join(diff, "，")+"（只影响文件字节，不影响数值摘要）")
}

// runVerify checks result files against the digests of their manifest
// without recomputing (e.g. a result bundle exported from the viewer).
func runVerify(args []string) int {
	fs := flag.NewFlagSet("verify", flag.ExitOnError)
	man := fs.String("manifest", "", "manifest.json")
	dir := fs.String("dir", "", "结果文件所在目录（默认为清单所在目录）")
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace verify -manifest 结果/manifest.json [-dir 结果目录]")
		fmt.Fprintln(os.Stderr, "不重新计算，只核对目录中的结果文件与清单记录的内容摘要是否一致（例如查看器导出的结果包）。全部一致时退出码为 0，否则为 1。")
		fs.PrintDefaults()
	}
	localize(fs, "verify")
	fs.Parse(args)
	if *man == "" {
		fs.Usage()
		return 2
	}
	m, err := readManifest(*man)
	if err != nil {
		printError(err)
		return 2
	}
	if *dir == "" {
		*dir = filepath.Dir(*man)
	}
	if len(m.Outputs) == 0 {
		fmt.Fprintln(os.Stderr, "清单没有输出摘要，无法核对")
		return 1
	}
	ok := true
	for _, x := range m.Outputs {
		p := filepath.Join(*dir, x.File)
		sum, lines, err := contentDigest(p)
		switch {
		case err != nil:
			fmt.Fprintf(os.Stderr, "  缺少  %s（%v）\n", x.File, err)
			ok = false
		case sum == x.ContentSHA256:
			fmt.Fprintf(os.Stderr, "  一致  %s（%d 行）\n", x.File, lines)
		default:
			fmt.Fprintf(os.Stderr, "  不同  %s（清单 %d 行，文件 %d 行）\n", x.File, x.Lines, lines)
			ok = false
		}
	}
	if ok {
		fmt.Fprintln(os.Stderr, "结果文件与清单一致")
		return 0
	}
	fmt.Fprintln(os.Stderr, "结果文件与清单不一致")
	return 1
}

// ---------------------------------------------------------------- policy

func runPolicy(args []string) int {
	fs := flag.NewFlagSet("policy", flag.ExitOnError)
	ff := addFilterFlags(fs)
	name := fs.String("name", "", "规则名称")
	out := fs.String("o", "", "写入此 JSON 文件（默认标准输出）")
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace policy [过滤选项] [-name B] [-o B.json]")
		fmt.Fprintln(os.Stderr, "把过滤选项写成带版本号的计数规则 JSON（所有字段及默认值都写出），供 compare -A/-B 使用。")
		fs.PrintDefaults()
	}
	localize(fs, "policy")
	fs.Parse(args)
	f, err := ff.filter()
	if err != nil {
		printError(err)
		return 2
	}
	data, _ := json.MarshalIndent(PolicyOf(f, *name), "", "  ")
	data = append(data, '\n')
	if *out == "" {
		textOut.Write(data)
		return 0
	}
	if err := os.WriteFile(*out, data, 0o644); err != nil {
		printError(err)
		return 1
	}
	return 0
}
