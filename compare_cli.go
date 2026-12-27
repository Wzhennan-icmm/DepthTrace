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
}

func addCompareFlags(fs *flag.FlagSet, a *compareArgs, withOut bool) {
	fs.StringVar(&a.in, "i", "", "输入 BAM（坐标排序、有索引）")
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
	fs.StringVar(&a.gzip, "gz", "auto", "bedGraph 与证据文件是否 BGZF 压缩: auto（区域合计 >10 Mb 时压缩）| yes | no")
	fs.BoolVar(&a.evidence, "evidence", false, "同时写出所有差异记录的证据明细 evidence.tsv(.gz)（也可之后用 depthtrace evidence 只回读候选区间）")
	fs.StringVar(&a.identity, "identity", "light", "清单记录的输入身份: light（大小、修改时间、头部、索引）| records（另加比较区域内记录内容的摘要，"+
		"不受重新压缩影响）| file（再加整个 BAM 文件的 SHA-256，适合归档）")
	fs.BoolVar(&a.profile, "profile", false, "结束时输出性能剖析")
	if withOut {
		fs.StringVar(&a.out, "o", "", "输出目录")
		fs.StringVar(&a.out, "out", "", "同 -o")
	}
	a.threads = addThreadsFlag(fs)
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
	sensitivity bool
}

func (a *compareArgs) job(ctx context.Context) (*compareJob, error) {
	if a.in == "" {
		return nil, errors.New("需要 -i 输入 BAM")
	}
	if a.polB == "" && !a.sensitivity {
		return nil, errors.New("需要 -B 规则 B（例如 -B \"q=30,P\"），或用 -sensitivity")
	}
	if a.polB != "" && a.sensitivity {
		return nil, errors.New("-sensitivity 自动生成规则 B，不能同时给出 -B")
	}
	j := &compareJob{bedPath: a.bed, window: a.window, tracks: a.tracks, gzip: a.gzip, evidence: a.evidence, identity: a.identity}
	switch j.identity {
	case "":
		j.identity = "light"
	case "light", "records", "file":
	default:
		return nil, errors.New("-identity 只能是 light、records 或 file")
	}
	var err error
	if j.pa, err = ParsePolicy(a.polA, "A"); err != nil {
		return nil, fmt.Errorf("规则 A: %w", err)
	}
	if a.sensitivity {
		j.pb = j.pa
		j.pb.Name = "B（A 去除不可判断）"
		n := 0
		if j.pa.MinMapQ > 0 {
			j.pb.MapQ255, n = "drop", n+1
		}
		if j.pa.MinIdentity > 0 {
			j.pb.IdentityUnknown, n = "drop", n+1
		}
		if j.pa.MinBaseQuality > 0 {
			j.pb.BaseQualUnknown, n = "drop", n+1
		}
		if n == 0 {
			return nil, errors.New("-sensitivity: 规则 A 没有会产生不可判断 reads 的条件（MAPQ 门槛、一致度或碱基质量门槛）")
		}
		j.sensitivity = true
	} else if j.pb, err = ParsePolicy(a.polB, "B"); err != nil {
		return nil, fmt.Errorf("规则 B: %w", err)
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
	switch a.tracks {
	case "auto", "all", "delta", "none":
	default:
		return nil, errors.New("-tracks 只能是 auto、all、delta 或 none")
	}
	switch a.gzip {
	case "auto", "yes", "no":
	default:
		return nil, errors.New("-gz 只能是 auto、yes 或 no")
	}
	if j.bf, err = OpenBam(a.in); err != nil {
		return nil, err
	}
	if err := ensureIndex(ctx, j.bf, *a.threads, true); err != nil {
		j.bf.Close()
		return nil, err
	}
	for _, rs := range a.regions {
		for _, r := range splitRegionList(rs) {
			if strings.TrimSpace(r) == "" {
				continue
			}
			reg, err := j.bf.ParseRegion(r)
			if err != nil {
				j.bf.Close()
				return nil, err
			}
			reg.Name = strings.TrimSpace(r)
			j.regions = append(j.regions, reg)
		}
	}
	if a.bed != "" {
		rs, err := ReadBed(j.bf, a.bed)
		if err != nil {
			j.bf.Close()
			return nil, err
		}
		j.regions = append(j.regions, rs...)
	}
	if len(j.regions) == 0 {
		j.bf.Close()
		return nil, errors.New("需要用 -R 或 -b 指定比较的区域")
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
	fs.Parse(args)
	if a.in == "" && fs.NArg() > 0 {
		a.in = fs.Arg(0)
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
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if err := setZLevel(*a.zlevel); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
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
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	defer j.bf.Close()
	o, err := runCompareJob(ctx, j, a.out, *a.threads)
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	m := compareManifest(j, o, argv)
	if replay != "" {
		m.Params["replay_of"] = replay
	}
	for _, p := range o.Outputs {
		if err := m.addOutput(p, "numeric"); err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		rel, _ := filepath.Rel(a.out, p)
		m.Outputs[len(m.Outputs)-1].File = rel
	}
	mp := filepath.Join(a.out, "manifest.json")
	if err := m.write(mp); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	printCompareSummary(j, o)
	fmt.Fprintf(os.Stderr, "输出目录: %s（清单 manifest.json）\n完成，用时 %.2fs（%d 线程）\n", a.out, time.Since(t0).Seconds(), *a.threads)
	prof.report(os.Stderr, *a.threads)
	return 0
}

func runCompareJob(ctx context.Context, j *compareJob, out string, threads int) (*CompareOpts, error) {
	var total int64
	for _, r := range mergeRegions(j.regions) {
		total += r.End - r.Start
	}
	tracks := j.tracks
	if tracks == "auto" {
		tracks = "all"
		if total > 10_000_000 {
			tracks = "delta"
		}
	}
	o := &CompareOpts{File: j.bf, Regions: j.regions, Window: j.window, A: j.fa, B: j.fb, NameA: j.pa.String(), NameB: j.pb.String(),
		Thresholds: j.thr, Threads: threads, Tracks: tracks, OutDir: out, Gzip: j.gzip, RecordDigest: j.identity != "light"}
	var evClose func() error
	if j.evidence {
		if err := os.MkdirAll(out, 0o755); err != nil {
			return nil, err
		}
		gz := j.gzip == "yes" || (j.gzip != "no" && total > 10_000_000)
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
		fmt.Fprintf(bw, "# deptrace compare evidence: all records whose counted bases differ between A and B (complete, not sampled)\n# A: %s\n# B: %s\n", o.NameA, o.NameB)
		io.WriteString(bw, evidHeader)
		o.EvidOut = bw
		o.Outputs = append(o.Outputs, p)
		evClose = func() error {
			err := bw.Flush()
			if e := cl(); err == nil {
				err = e
			}
			return err
		}
	}
	err := Compare(ctx, o)
	if evClose != nil {
		if e := evClose(); err == nil {
			err = e
		}
	}
	if err != nil {
		return nil, err
	}
	// outputs listed in a fixed order: tables, tracks, evidence
	var files []string
	ip := filepath.Join(out, "intervals.tsv")
	if err := writeIntervals(ip, j, o); err != nil {
		return nil, err
	}
	rp := filepath.Join(out, "reasons.tsv")
	if err := writeReasons(rp, o); err != nil {
		return nil, err
	}
	files = append(files, ip, rp)
	o.Outputs = append(files, o.Outputs...)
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
	var b []byte
	for _, iv := range o.Intervals {
		L := iv.End - iv.Start
		var cnt [nCauses]int64
		var cntSum int64
		for c := range cnt {
			cnt[c] = causeBases(iv.reasons, 1<<c)
			cntSum += cnt[c]
		}
		d := int64(iv.sumA) - int64(iv.sumB)
		b = b[:0]
		b = strconv.AppendInt(b, int64(iv.ID), 10)
		b = append(b, '\t')
		b = strconv.AppendInt(b, int64(iv.Region), 10)
		b = append(b, '\t')
		b = append(b, tsvSafe(iv.Name)...)
		b = fmt.Appendf(b, "\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f",
			o.File.Refs[iv.Tid].Name, iv.Start, iv.End, L, iv.sumA, iv.sumB, d,
			f3(float64(iv.sumA)/float64(L)), f3(float64(iv.sumB)/float64(L)), f3(float64(d)/float64(L)),
			iv.aOnly, iv.bOnly, cntSum, cnt[0], cnt[1], cnt[2], cnt[3], 100*float64(iv.covA)/float64(L), 100*float64(iv.covB)/float64(L))
		for _, p := range []float64{0.5, 0.1, 0.9} {
			b = fmt.Appendf(b, "\t%d\t%d", quantileOf(iv.hA, p, L), quantileOf(iv.hB, p, L))
		}
		b = fmt.Appendf(b, "\t%d\t%d", iv.maxA, iv.maxB)
		for k := range o.Thresholds {
			b = fmt.Appendf(b, "\t%d\t%d", iv.lost[k], iv.gained[k])
		}
		b = append(b, '\n')
		bw.Write(b)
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
	for _, iv := range o.Intervals {
		for _, r := range reasonTable(iv.reasons) {
			fmt.Fprintf(bw, "%d\t%s\t%s\t%d\t%d\t%d\t%d\n", iv.ID, r.Kind, r.Reasons, r.Records, r.Bases, r.Plus, r.Minus)
		}
	}
	if err := bw.Flush(); err != nil {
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
	m.Params = map[string]any{"window": j.window, "thresholds": j.thr, "tracks": o.Tracks, "evidence": j.evidence, "bed": j.bedPath}
	if j.sensitivity {
		m.Params["sensitivity"] = "B = A 但不可判断的 reads 全部去除"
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
	m.Counts = map[string]uint64{"A_identity_unknown": uint64(o.Undet[0].identity), "A_mapq255": uint64(o.Undet[0].mapq255),
		"A_base_quality_unknown": uint64(o.Undet[0].qual), "B_identity_unknown": uint64(o.Undet[1].identity),
		"B_mapq255": uint64(o.Undet[1].mapq255), "B_base_quality_unknown": uint64(o.Undet[1].qual), "evidence_records": uint64(o.EvidTotal)}
	m.Summary = compareSummary(o)
	return m
}

// compareSummary totals the intervals: sums, parts of the difference and
// threshold flips.
func compareSummary(o *CompareOpts) map[string]any {
	var sa, sb uint64
	var ao, bo int64
	var cnt [nCauses]int64
	lost, gained := make([]int64, len(o.Thresholds)), make([]int64, len(o.Thresholds))
	for _, iv := range o.Intervals {
		sa += iv.sumA
		sb += iv.sumB
		ao += iv.aOnly
		bo += iv.bOnly
		for c := range cnt {
			cnt[c] += causeBases(iv.reasons, 1<<c)
		}
		for k := range lost {
			lost[k] += iv.lost[k]
			gained[k] += iv.gained[k]
		}
	}
	sm := map[string]any{"intervals": len(o.Intervals), "A_sum": sa, "B_sum": sb, "delta_sum": int64(sa) - int64(sb),
		"A_only_bases": ao, "B_only_bases": bo, "counting_bases": cnt[0] + cnt[1] + cnt[2] + cnt[3],
		"counting_deletion_bases": cnt[0], "counting_quality_bases": cnt[1], "counting_overlap_bases": cnt[2],
		"counting_transfer_bases": cnt[3], "evidence_records": o.EvidTotal}
	for k, t := range o.Thresholds {
		sm[fmt.Sprintf("lost_%d", t)] = lost[k]
		sm[fmt.Sprintf("gained_%d", t)] = gained[k]
	}
	return sm
}

func printCompareSummary(j *compareJob, o *CompareOpts) {
	var sa, sb uint64
	var ao, bo int64
	var lost, gained []int64
	lost, gained = make([]int64, len(o.Thresholds)), make([]int64, len(o.Thresholds))
	for _, iv := range o.Intervals {
		sa += iv.sumA
		sb += iv.sumB
		ao += iv.aOnly
		bo += iv.bOnly
		for k := range lost {
			lost[k] += iv.lost[k]
			gained[k] += iv.gained[k]
		}
	}
	fmt.Fprintf(os.Stderr, "A (%s): %d read-bases；B (%s): %d read-bases；差 %d（只在 A %d，只在 B %d）\n",
		j.pa.String(), sa, j.pb.String(), sb, int64(sa)-int64(sb), ao, bo)
	for k, t := range o.Thresholds {
		fmt.Fprintf(os.Stderr, "阈值 %d×: %d 个碱基 A≥%d 而 B<%d，%d 个碱基 B≥%d 而 A<%d\n", t, lost[k], t, t, gained[k], t, t)
	}
	var cnt [nCauses]int64
	for _, iv := range o.Intervals {
		for c := range cnt {
			cnt[c] += causeBases(iv.reasons, 1<<c)
		}
	}
	if cnt != [nCauses]int64{} {
		fmt.Fprintf(os.Stderr, "计数方式差 %d（缺失 %d，碱基质量 %d，配对重叠 %d，重叠转移 %d）\n",
			cnt[0]+cnt[1]+cnt[2]+cnt[3], cnt[0], cnt[1], cnt[2], cnt[3])
	}
	if j.sensitivity {
		var bo, gained int64
		for _, iv := range o.Intervals {
			bo += iv.bOnly
			for _, g := range iv.gained {
				gained += g
			}
		}
		if bo == 0 && gained == 0 {
			fmt.Fprintln(os.Stderr, "敏感性：去除不可判断的 reads 后深度处处不增（B ≤ A），上表的下穿碱基即结论依赖这些 reads 的位置")
		} else {
			fmt.Fprintf(os.Stderr, "警告：敏感性比较出现 B > A（只在 B %d，上穿 %d），请报告此问题\n", bo, gained)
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
	threads := addThreadsFlag(fs)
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
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	m, err := readManifest(*man)
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	bf, fa, fb, err := openFromManifest(m)
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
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
				fmt.Fprintln(os.Stderr, "错误:", err)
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
				fmt.Fprintf(os.Stderr, "错误: BAM 中没有 %s\n", r.Chrom)
				return 1
			}
			regions = append(regions, Region{Tid: tid, Start: r.Start, End: r.End, Name: r.Name})
		}
	}
	var w io.Writer = os.Stdout
	var closeFn func() error
	if *out != "" {
		gz := strings.HasSuffix(*out, ".gz")
		ww, cl, err := createOut(*out, !gz, *threads)
		if err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		w, closeFn = ww, cl
	}
	bw := bufio.NewWriterSize(w, 1<<20)
	pa, pb := m.Policies["A"], m.Policies["B"]
	fmt.Fprintf(bw, "# depthtrace evidence (complete, not sampled) from %s\n# A: %s\n# B: %s\n", *man, pa.String(), pb.String())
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
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	fmt.Fprintf(os.Stderr, "%d 条记录在两套规则下计数不同\n", o.EvidTotal)
	return 0
}

// openFromManifest opens the manifest's BAM, warns about changed inputs and
// returns the two policies' filters.
func openFromManifest(m *Manifest) (*BamFile, Filter, Filter, error) {
	if len(m.Inputs) == 0 {
		return nil, Filter{}, Filter{}, errors.New("清单中没有输入文件")
	}
	path := m.Inputs[0].AbsPath
	if _, err := os.Stat(path); err != nil {
		path = m.Inputs[0].Path
	}
	bf, err := OpenBam(path)
	if err != nil {
		return nil, Filter{}, Filter{}, err
	}
	for _, d := range checkInputs(m, []*BamFile{bf}) {
		fmt.Fprintln(os.Stderr, "警告:", d)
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

func runReplay(args []string) int {
	fs := flag.NewFlagSet("replay", flag.ExitOnError)
	man := fs.String("manifest", "", "compare 或查看器导出的 manifest.json")
	out := fs.String("o", "", "复算输出目录（默认为清单所在目录下的 replay/）")
	fs.StringVar(out, "out", "", "同 -o")
	threads := addThreadsFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, `用法: depthtrace replay -manifest review/manifest.json [-o replay/]

按清单中的输入、规则（含默认值）、区域和参数重新计算，报告分三项：
  输入身份  文件大小、修改时间、BAM 头部、索引、@SQ（含 M5）；清单记录了记录摘要或文件摘要时核对内容
  数值结果  每个输出文件未压缩文本的 SHA-256；证据另核对去掉 record_id/mate_record 的稳定摘要
  呈现配置  压缩方式、线程数、查看器视图等，只报告，不参与数值核对
退出码: 0 = 输入身份已核验且数值结果完全一致；1 = 数值结果不同；3 = 数值结果一致但输入身份未能核验
       （例如修改时间改变而清单只有轻量指纹），或清单只记录了总差（旧版查看器清单）。`)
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
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if _, ok := m.Policies["A"]; !ok || len(m.Inputs) == 0 {
		fmt.Fprintln(os.Stderr, "错误: 目前只支持复算 compare 的清单")
		return 2
	}
	if *out == "" {
		*out = filepath.Join(filepath.Dir(*man), "replay")
	}
	// rebuild the arguments from the manifest (policies as JSON files)
	tmp, err := os.MkdirTemp("", "depthtrace-replay-")
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	defer os.RemoveAll(tmp)
	var a compareArgs
	pfs := flag.NewFlagSet("replay-args", flag.ContinueOnError)
	addCompareFlags(pfs, &a, true)
	*a.threads = *threads
	in0 := m.Inputs[0]
	a.in = in0.AbsPath
	if _, err := os.Stat(a.in); err != nil {
		a.in = in0.Path
	}
	for _, k := range []string{"A", "B"} {
		data, _ := json.Marshal(m.Policies[k])
		p := filepath.Join(tmp, k+".json")
		os.WriteFile(p, data, 0o644)
		if k == "A" {
			a.polA = p
		} else {
			a.polB = p
		}
	}
	// regions (with their names and order) as a BED file
	var bed strings.Builder
	for _, r := range m.Regions {
		name := strings.Join(strings.Fields(r.Name), "_")
		if name == "" {
			name = "."
		}
		fmt.Fprintf(&bed, "%s\t%d\t%d\t%s\n", r.Chrom, r.Start, r.End, name)
	}
	a.bed = filepath.Join(tmp, "regions.bed")
	os.WriteFile(a.bed, []byte(bed.String()), 0o644)
	num := func(k string) float64 {
		v, _ := m.Params[k].(float64)
		return v
	}
	a.window = int64(num("window"))
	if th, ok := m.Params["thresholds"].([]any); ok {
		var s []string
		for _, x := range th {
			s = append(s, strconv.Itoa(int(x.(float64))))
		}
		a.thr = strings.Join(s, ",")
	}
	if v, ok := m.Params["tracks"].(string); ok {
		a.tracks = v
	}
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
	a.identity = in0.Identity
	switch {
	case in0.FileSHA256 != "":
		a.identity = "file"
	case in0.Records != nil:
		a.identity = "records"
	case a.identity == "":
		a.identity = "light"
	}
	a.out = *out
	fmt.Fprintf(os.Stderr, "复算 %s → %s\n", *man, *out)
	if code := compareMain(&a, append([]string{"depthtrace"}, os.Args[1:]...), *man); code != 0 {
		return code
	}
	nm, err := readManifest(filepath.Join(*out, "manifest.json"))
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	fmt.Fprintln(os.Stderr, "\n复算报告")
	idOK := reportIdentity(m, nm)
	numOK, weak := reportNumbers(m, nm)
	reportPresentation(m, nm)
	if nm.Tool.Contract != m.Tool.Contract {
		fmt.Fprintf(os.Stderr, "注意: 计数规则版本不同（%s → %s）\n", m.Tool.Contract, nm.Tool.Contract)
	}
	switch {
	case !numOK:
		fmt.Fprintln(os.Stderr, "结论: 复算结果与清单不一致")
		return 1
	case weak:
		fmt.Fprintln(os.Stderr, "结论: 只核对了总差，不能作为完整核验（请用新版重新导出清单）")
		return 3
	case !idOK:
		fmt.Fprintln(os.Stderr, "结论: 数值结果一致，但输入身份未能核验")
		return 3
	}
	fmt.Fprintln(os.Stderr, "结论: 复算结果与清单完全一致（输入身份已核验，数值结果相同）")
	return 0
}

// reportIdentity compares the input identity recorded in a manifest with a
// fresh one: light fingerprints always, record and file digests when the
// manifest has them. It reports whether the identity is verified.
func reportIdentity(m, nm *Manifest) bool {
	ok := true
	for i, in := range m.Inputs {
		if i >= len(nm.Inputs) {
			break
		}
		cur := nm.Inputs[i]
		var bad, warn, good []string
		if cur.HeaderSHA256 != in.HeaderSHA256 {
			bad = append(bad, "BAM 头部（样本、读组、参考序列列表）不同")
		}
		if m.Reference != nil && nm.Reference != nil && m.Reference.SQSHA256 != nm.Reference.SQSHA256 {
			bad = append(bad, "@SQ 名称、长度或 M5 不同")
		}
		content := ""
		switch {
		case in.FileSHA256 != "" && cur.FileSHA256 == in.FileSHA256:
			content = "文件逐字节相同（SHA-256）"
		case in.Records != nil && cur.Records != nil && cur.Records.SHA256 == in.Records.SHA256 && cur.Records.Count == in.Records.Count:
			content = fmt.Sprintf("比较区域内 %d 条记录内容相同", cur.Records.Count)
			if in.FileSHA256 != "" {
				content += "（文件字节不同：重新压缩或重新分块）"
			}
		case in.Records != nil && cur.Records != nil:
			bad = append(bad, fmt.Sprintf("比较区域内的记录不同（%d → %d 条，摘要不同）", in.Records.Count, cur.Records.Count))
		case in.FileSHA256 != "":
			bad = append(bad, "文件 SHA-256 不同")
		}
		if content != "" {
			good = append(good, content)
		} else if len(bad) == 0 { // light fingerprints only
			if cur.Size != in.Size {
				bad = append(bad, fmt.Sprintf("文件大小不同（%d → %d 字节）", in.Size, cur.Size))
			} else if cur.Mtime != in.Mtime {
				warn = append(warn, fmt.Sprintf("修改时间不同（%s → %s），清单只有轻量指纹，无法确认内容未变（导出时用 -identity records 可核对记录内容）", in.Mtime, cur.Mtime))
			}
			if in.Index != nil && cur.Index != nil && in.Index.SHA256 != cur.Index.SHA256 {
				warn = append(warn, "索引文件不同")
			}
			if len(warn) == 0 && len(bad) == 0 {
				good = append(good, "轻量指纹一致（大小、修改时间、头部、索引）；未核对记录内容")
			}
		}
		switch {
		case len(bad) > 0:
			ok = false
			fmt.Fprintf(os.Stderr, "  输入身份  已改变  %s: %s\n", in.Path, strings.Join(bad, "；"))
		case len(warn) > 0:
			ok = false
			fmt.Fprintf(os.Stderr, "  输入身份  未能核验  %s: %s\n", in.Path, strings.Join(warn, "；"))
		default:
			fmt.Fprintf(os.Stderr, "  输入身份  已核验  %s: %s\n", in.Path, strings.Join(good, "；"))
		}
	}
	return ok
}

// reportNumbers compares the output digests; weak is set for manifests that
// hold no digests (viewer manifests before 2.1), where only the total
// difference can be compared.
func reportNumbers(m, nm *Manifest) (ok, weak bool) {
	if len(m.Outputs) == 0 {
		fmt.Fprintf(os.Stderr, "  数值结果  仅总差  清单没有输出摘要（旧版查看器清单）：delta_sum 原 %v，现 %v\n", m.Summary["delta_sum"], nm.Summary["delta_sum"])
		return fmt.Sprint(m.Summary["delta_sum"]) == fmt.Sprint(nm.Summary["delta_sum"]), true
	}
	old := map[string]outputInfo{}
	for _, x := range m.Outputs {
		old[x.File] = x
	}
	ok = true
	var lines []string
	for _, x := range nm.Outputs {
		o, found := old[x.File]
		switch {
		case !found:
			lines = append(lines, fmt.Sprintf("    新增  %s", x.File))
			ok = false
		case o.ContentSHA256 == x.ContentSHA256:
			lines = append(lines, fmt.Sprintf("    一致  %s（%d 行）", x.File, x.Lines))
		case o.StableSHA256 != "" && o.StableSHA256 == x.StableSHA256:
			lines = append(lines, fmt.Sprintf("    一致  %s（%d 行；record_id 随 BGZF 偏移改变，其余各列相同）", x.File, x.Lines))
		default:
			lines = append(lines, fmt.Sprintf("    不同  %s（原 %d 行，现 %d 行）", x.File, o.Lines, x.Lines))
			ok = false
		}
		delete(old, x.File)
	}
	for f := range old {
		lines = append(lines, fmt.Sprintf("    缺少  %s", f))
		ok = false
	}
	if ok {
		fmt.Fprintf(os.Stderr, "  数值结果  相同  %d 个输出文件的内容摘要全部一致\n", len(nm.Outputs))
	} else {
		fmt.Fprintln(os.Stderr, "  数值结果  不同")
	}
	for _, l := range lines {
		fmt.Fprintln(os.Stderr, l)
	}
	return ok, false
}

// reportPresentation lists how the two runs were computed or shown; it does
// not take part in the verdict.
func reportPresentation(m, nm *Manifest) {
	if src, _ := m.Presentation["source"].(string); src == "viewer" {
		fmt.Fprintf(os.Stderr, "  呈现配置  不参与核对  原结果来自查看器（视图 %v，bin %v，宽 %v 像素）；复算为命令行无损输出\n",
			m.Presentation["view"], m.Presentation["bin"], m.Presentation["px"])
		return
	}
	var diff []string
	for _, k := range []string{"gzip", "zlevel"} {
		if a, b := fmt.Sprint(m.Presentation[k]), fmt.Sprint(nm.Presentation[k]); a != b {
			diff = append(diff, fmt.Sprintf("%s %s → %s", k, a, b))
		}
	}
	if len(diff) == 0 {
		fmt.Fprintf(os.Stderr, "  呈现配置  相同  压缩 %v，级别 %v（线程数 %v → %v 不影响结果）\n",
			nm.Presentation["gzip"], nm.Presentation["zlevel"], m.Presentation["threads"], nm.Presentation["threads"])
		return
	}
	fmt.Fprintf(os.Stderr, "  呈现配置  不同  %s（只影响文件字节，不影响数值摘要）\n", strings.Join(diff, "，"))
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
		fmt.Fprintln(os.Stderr, "错误:", err)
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
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	data, _ := json.MarshalIndent(PolicyOf(f, *name), "", "  ")
	data = append(data, '\n')
	if *out == "" {
		os.Stdout.Write(data)
		return 0
	}
	if err := os.WriteFile(*out, data, 0o644); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	return 0
}
