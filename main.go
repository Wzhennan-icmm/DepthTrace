package main

import (
	"bufio"
	"context"
	"errors"
	"flag"
	"fmt"
	"io"
	"math"
	"os"
	"os/signal"
	"path/filepath"
	"runtime"
	"runtime/pprof"
	"slices"
	"sort"
	"strings"
	"time"
)

const version = "2.2.1"

// Prefer the current prefix. Explicitly setting a new variable to an empty
// string must also override an inherited setting from an older installation.
func depthTraceEnv(key string) string {
	if v, ok := os.LookupEnv("DEPTHTRACE_" + key); ok {
		return v
	}
	return os.Getenv("DEPTRACE_" + key)
}

func usage() {
	fmt.Fprintf(os.Stderr, `DepthTrace %s — 可审计的 BAM 测序深度计算、对比与可视化

用法:
  depthtrace                         启动图形界面（浏览器打开）
  depthtrace gui   [选项] [a.bam ...] 启动图形界面
  depthtrace depth [选项] -i in.bam   命令行计算深度（输出与 PanDepth 相同格式）
  depthtrace plot  [选项] -i in.bam   命令行直接出图（SVG / PDF，无需浏览器）
  depthtrace index [选项] in.bam      为 BAM 建立 .bai/.csi 索引
  depthtrace compare -i in.bam -R 区域 -A 规则A -B 规则B -o 目录
                                   两套计数规则逐碱基精确比较：差值、原因组合、阈值翻转、证据
  depthtrace evidence -manifest 清单 [-R 区间]  回读候选区间，列出计数不同的全部记录
  depthtrace replay -manifest 清单    按清单复算，分别报告输入身份、数值结果、呈现配置
  depthtrace verify -manifest 清单    不复算，只核对结果文件与清单摘要（如查看器导出的结果包）
  depthtrace policy [过滤选项]        把过滤选项写成带版本号的规则 JSON
  depthtrace recipe -A 规则           写出 samtools depth / mosdepth / PanDepth 的对应命令，列出无对应选项的条件
  depthtrace version

运行 "depthtrace <命令> -h" 查看各命令的选项。English help: depthtrace help en，或设置 DEPTHTRACE_LANG=en。
`, version)
}

// exit stops a CPU profile (DEPTHTRACE_CPUPROFILE=file, for development) and exits.
func exit(code int) {
	pprof.StopCPUProfile()
	os.Exit(code)
}

func main() {
	if p := depthTraceEnv("CPUPROFILE"); p != "" {
		if f, err := os.Create(p); err == nil {
			pprof.StartCPUProfile(f)
		}
	}
	args := os.Args[1:]
	if len(args) == 0 {
		runGUI(nil)
		return
	}
	switch args[0] {
	case "gui", "serve":
		runGUI(args[1:])
	case "depth":
		exit(runDepth(args[1:]))
	case "plot":
		exit(runPlot(args[1:]))
	case "index":
		exit(runIndex(args[1:]))
	case "compare":
		exit(runCompare(args[1:]))
	case "evidence":
		exit(runEvidence(args[1:]))
	case "replay":
		exit(runReplay(args[1:]))
	case "verify":
		exit(runVerify(args[1:]))
	case "recipe":
		exit(runRecipe(args[1:]))
	case "policy":
		exit(runPolicy(args[1:]))
	case "version", "-v", "--version":
		fmt.Println("DepthTrace", version)
	case "-h", "--help", "help":
		if english() || (len(args) > 1 && strings.HasPrefix(strings.ToLower(args[1]), "en")) {
			fmt.Fprintf(os.Stderr, usageEn, version)
			return
		}
		usage()
	default:
		if strings.HasSuffix(strings.ToLower(args[0]), ".bam") {
			runGUI(args) // e.g. drag-and-drop BAM files onto the executable
			return
		}
		usage()
		os.Exit(2)
	}
}

type multiFlag []string

func (m *multiFlag) String() string     { return strings.Join(*m, ",") }
func (m *multiFlag) Set(v string) error { *m = append(*m, v); return nil }

// filterFlags are the read filters shared by depth and plot.
type filterFlags struct {
	mapq, excl, incl, minLen, bq  *int
	del, overlap, unique, primary *bool
	minID                         *float64
	mapq255, noID, noQual         *string
}

func addFilterFlags(fs *flag.FlagSet) *filterFlags {
	f := &filterFlags{
		mapq:    fs.Int("q", 0, "最小 MAPQ"),
		excl:    fs.Int("x", 1796, "排除含有这些 FLAG 位的 reads"),
		incl:    fs.Int("incl", 0, "只保留含有全部这些 FLAG 位的 reads"),
		del:     fs.Bool("J", false, "缺失 (CIGAR D) 位点也计入深度（同 samtools depth -J）"),
		overlap: fs.Bool("s", false, "配对 reads 重叠区域只计一次（同 samtools depth -s）"),
		unique: fs.Bool("u", false, "只用唯一比对的 reads：去掉 MAPQ=0、次要比对，以及比对软件标为多重比对的 reads\n"+
			"（NH>1、XS≥AS、X0>1、XT:A:R）；更严格可同时提高 -q"),
		primary: fs.Bool("P", false, "每条 read 只用最优比对（主比对）：排除次要比对 0x100 和补充比对 0x800，三代测序常用"),
		minID: fs.Float64("minid", 0, "最小比对一致度，如 0.9 或 90（%）：匹配/(匹配+错配+插入缺失次数)，即 1−minimap2 的 de；\n"+
			"需要 NM 标签、=/X 形式的 CIGAR 或 de 标签，都没有的 reads 保留并给出提示"),
		minLen: fs.Int("minlen", 0, "最小比对长度 (bp)：read 上参与比对的碱基数（M/I/=/X，不含剪切）"),
		mapq255: fs.String("mapq255", "keep", "MAPQ=255 表示“比对质量不可用”（SAM 规范）。设置了 MAPQ 门槛（-q>0 或 -u）时这类 reads\n"+
			"keep = 保留（如 STAR 用 255 表示唯一比对）或 drop = 去除；两种情况都会计数并提示"),
		noID:   fs.String("noid", "keep", "设置 -minid 时无法计算一致度的 reads（无 NM、=/X 或 de）: keep 保留 或 drop 去除；都会计数并提示"),
		bq:     fs.Int("bq", 0, "最小碱基质量：M/=/X 中质量低于此值的碱基不计入深度（同 samtools depth -q；缺失 D 不受影响）"),
		noQual: fs.String("noqual", "keep", "设置 -bq 时没有碱基质量（QUAL 为 *）的 reads: keep 保留（全部碱基计入）或 drop 去除；都会计数并提示"),
	}
	fs.BoolVar(f.unique, "unique", false, "同 -u")
	fs.BoolVar(f.primary, "primary", false, "同 -P")
	return f
}

func (f *filterFlags) filter() (Filter, error) {
	id := *f.minID
	if id < 0 || id > 100 || math.IsNaN(id) {
		return Filter{}, errors.New("-minid 应为 0–1 的小数或 0–100 的百分数")
	}
	if *f.minLen < 0 || *f.mapq < 0 || *f.mapq > 255 {
		return Filter{}, errors.New("-q 应为 0–255，-minlen 不能为负数")
	}
	if *f.bq < 0 || *f.bq > 93 {
		return Filter{}, errors.New("-bq 应为 0–93")
	}
	if *f.excl < 0 || *f.excl > 0xffff || *f.incl < 0 || *f.incl > 0xffff {
		return Filter{}, errors.New("-x / -incl 应为 0–65535")
	}
	drop := func(v, name string) (bool, error) {
		switch strings.ToLower(strings.TrimSpace(v)) {
		case "keep", "":
			return false, nil
		case "drop":
			return true, nil
		}
		return false, fmt.Errorf("%s 只能是 keep 或 drop", name)
	}
	d255, err := drop(*f.mapq255, "-mapq255")
	if err != nil {
		return Filter{}, err
	}
	dID, err := drop(*f.noID, "-noid")
	if err != nil {
		return Filter{}, err
	}
	dQ, err := drop(*f.noQual, "-noqual")
	if err != nil {
		return Filter{}, err
	}
	flt := Filter{MinMapQ: *f.mapq, Excl: uint16(*f.excl), Incl: uint16(*f.incl), CountDel: *f.del, NoOverlap: *f.overlap,
		Unique: *f.unique, Primary: *f.primary, MinIdent: id, MinLen: *f.minLen, MapQ255Drop: d255, NoIdentDrop: dID,
		MinBaseQ: *f.bq, NoQualDrop: dQ}
	flt.normalize()
	return flt, nil
}

// addThreadsFlag registers -t and its alias -threads; 0 means all CPU cores.
func addThreadsFlag(fs *flag.FlagSet) *int {
	t := fs.Int("t", 0, fmt.Sprintf("线程数，0 = 全部 CPU 核（本机 %d 个）；限制后 CPU 占用不超过这么多个核", runtime.NumCPU()))
	fs.IntVar(t, "threads", 0, "同 -t")
	return t
}

var procs0 = runtime.GOMAXPROCS(0)

// resolveThreads turns a -t value into a worker count: 0 = all cores, at
// most 4 per core (each worker holds its own buffers).
func resolveThreads(t int) (int, error) {
	n := runtime.NumCPU()
	switch {
	case t < 0:
		return 0, errors.New("线程数不能为负数（0 表示全部 CPU 核）")
	case t == 0:
		return n, nil
	case t > 4*n:
		return 4 * n, nil
	}
	return t, nil
}

// setProcs keeps the process within t cores, so -t also bounds the work
// outside the workers (output compression, garbage collection).
func setProcs(t int) { runtime.GOMAXPROCS(max(1, min(t, procs0))) }

// useThreads resolves *t in place and applies it to the process.
func useThreads(t *int) error {
	n, err := resolveThreads(*t)
	if err != nil {
		return err
	}
	if *t > n {
		fmt.Fprintf(os.Stderr, "注意: -t %d 超过 CPU 核数的 4 倍，已改为 %d\n", *t, n)
	}
	*t = n
	setProcs(n)
	return nil
}

// checkStep validates a window step (bedtools makewindows -s).
func checkStep(win, step int64, bedgraph bool) error {
	switch {
	case step < 0 || win < 0:
		return errors.New("-w 和 -step 不能为负数")
	case step > 0 && win == 0:
		return errors.New("-step 需要和 -w（窗口大小）一起用")
	case step > 0 && win/step > maxStepRatio:
		return fmt.Errorf("-step 太小：窗口 %d bp 时步长至少 %d bp", win, (win+maxStepRatio-1)/maxStepRatio)
	case bedgraph && step > 0 && step < win:
		return errors.New("bedGraph 的区间不能重叠，滑动窗口（-step 小于 -w）请用默认格式或 -fmt detail")
	}
	return nil
}

// warnUndetermined reports reads whose filter attribute could not be
// determined, and what the policy did with them.
func warnUndetermined(noIdent, mapq255, noQual uint64, f Filter) {
	if noIdent > 0 {
		act := "保留（未按 -minid 过滤；-noid drop 可去除）"
		if f.NoIdentDrop {
			act = "按 -noid drop 去除"
		}
		fmt.Fprintf(os.Stderr, "注意: %d 条 reads 没有 NM 标签（也没有 =/X CIGAR 或 de 标签），无法计算一致度，已%s\n", noIdent, act)
	}
	if mapq255 > 0 {
		act := "保留（-mapq255 drop 可去除）"
		if f.MapQ255Drop {
			act = "按 -mapq255 drop 去除"
		}
		fmt.Fprintf(os.Stderr, "注意: %d 条 reads 的 MAPQ=255（比对质量不可用），设置了 MAPQ 门槛，已%s\n", mapq255, act)
	}
	if noQual > 0 {
		act := "保留，全部碱基计入（-noqual drop 可去除）"
		if f.NoQualDrop {
			act = "按 -noqual drop 去除"
		}
		fmt.Fprintf(os.Stderr, "注意: %d 条 reads 没有碱基质量（QUAL 为 *），设置了 -bq，已%s\n", noQual, act)
	}
}

func signalContext() (context.Context, context.CancelFunc) {
	return signal.NotifyContext(context.Background(), os.Interrupt)
}

func ensureIndex(ctx context.Context, bf *BamFile, threads int, save bool) error {
	if bf.index() != nil {
		return nil
	}
	if bf.IdxNote != "" {
		fmt.Fprintln(os.Stderr, "提示:", bf.IdxNote)
	}
	fmt.Fprintf(os.Stderr, "%s 没有可用索引，正在扫描建立索引…\n", bf.Name)
	t0 := time.Now()
	ix, err := bf.BuildIndex(ctx, threads, nil)
	if err != nil {
		return err
	}
	path := ""
	if save {
		path = bf.Path + "." + strings.ToLower(ix.Kind)
		if err := ix.WriteIndex(path); err != nil {
			fmt.Fprintf(os.Stderr, "提示: 无法写入索引文件 (%v)，仅在内存中使用\n", err)
			path = ""
		}
	}
	bf.setIndex(ix, path, ix.Kind, "")
	fmt.Fprintf(os.Stderr, "索引完成 (%s, %.1fs) %s\n", ix.Kind, time.Since(t0).Seconds(), path)
	return nil
}

func runIndex(args []string) int {
	fs := flag.NewFlagSet("index", flag.ExitOnError)
	threads := addThreadsFlag(fs)
	csi := fs.Bool("c", false, "强制生成 CSI 索引")
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace index [-t 线程] [-c] in.bam [更多.bam]")
		fs.PrintDefaults()
	}
	localize(fs, "index")
	fs.Parse(args)
	if fs.NArg() == 0 {
		fs.Usage()
		return 2
	}
	if err := useThreads(threads); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	ctx, cancel := signalContext()
	defer cancel()
	for _, p := range fs.Args() {
		bf, err := OpenBam(p)
		if err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		t0 := time.Now()
		ix, err := bf.BuildIndex(ctx, *threads, nil)
		if err == nil && *csi && ix.Kind == "BAI" {
			ix = baiToCSI(ix)
		}
		if err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		out := p + "." + strings.ToLower(ix.Kind)
		if err := ix.WriteIndex(out); err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		fmt.Fprintf(os.Stderr, "%s  (%.1fs)\n", out, time.Since(t0).Seconds())
		bf.Close()
	}
	return 0
}

// baiToCSI converts a BAI-style index (min_shift 14, depth 5) into CSI form.
func baiToCSI(ix *Index) *Index {
	c := &Index{Kind: "CSI", MinShift: 14, Depth: 5, Refs: ix.Refs, NoCoor: ix.NoCoor}
	for t := range c.Refs {
		ri := &c.Refs[t]
		ri.Loff = make(map[uint32]uint64, len(ri.Bins))
		for bin := range ri.Bins {
			l := uint(0)
			for x := int64(bin); x > 0; x = (x - 1) >> 3 {
				l++
			}
			bot := (int64(bin) - binFirst(l)) << (3 * (5 - l))
			if bot < int64(len(ri.Lin)) {
				ri.Loff[bin] = ri.Lin[bot]
			}
		}
		ri.Lin = nil
	}
	return c
}

type nopCloser struct{ io.Writer }

func (nopCloser) Close() error { return nil }

func createOut(path string, plain bool, threads int) (io.WriteCloser, func() error, error) {
	f, err := os.Create(path)
	if err != nil {
		return nil, nil, err
	}
	if plain {
		return f, f.Close, nil
	}
	bw := newBGZFWriter(f, threads)
	return bw, func() error {
		err := bw.Close()
		if e := f.Close(); err == nil {
			err = e
		}
		return err
	}, nil
}

func runDepth(args []string) int {
	fs := flag.NewFlagSet("depth", flag.ExitOnError)
	in := fs.String("i", "", "输入 BAM 文件（坐标排序；有 .bai/.csi 索引时多线程并行）")
	prefix := fs.String("o", "", "输出文件前缀")
	win := fs.Int64("w", 0, "窗口大小 (bp)，输出 前缀.win.stat.gz（同 bedtools makewindows -w）")
	step := fs.Int64("step", 0, "窗口步长 (bp)，同 bedtools makewindows -s：小于 -w 时为重叠的滑动窗口；默认等于 -w")
	bed := fs.String("b", "", "BED 区域文件，输出 前缀.bed.stat.gz")
	all := fs.Bool("a", false, "输出所有位点深度（含 0），前缀.site.gz")
	covSites := fs.Bool("S", false, "只输出深度>0 的位点，前缀.site.gz")
	var regions multiFlag
	fs.Var(&regions, "R", "只计算指定区域，如 chr1 或 chr1:1,000-2,000（可多次或用逗号分隔）")
	ff := addFilterFlags(fs)
	gff := fs.String("g", "", "基因注释 GFF3/GTF/BED12，输出 前缀.gene.stat.gz（同 PanDepth -g）")
	feature := fs.String("f", "CDS", "-g 统计的特征类型: CDS 或 exon（同 PanDepth -f）")
	geneLevel := fs.Bool("gene", false, "-g 按基因合并所有转录本（默认与 PanDepth 相同，每个转录本一行）")
	threads := addThreadsFlag(fs)
	ref := fs.String("r", "", "参考基因组 FASTA（配合 -c 计算窗口 GC 含量）")
	gc := fs.Bool("c", false, "在窗口输出中增加 GC(%) 列（需要 -r）")
	format := fs.String("fmt", "pandepth", "窗口输出格式: pandepth | bedgraph | detail")
	stdout := fs.Bool("stdout", false, "把主要结果（窗口>位点>染色体统计）以文本写到标准输出")
	plain := fs.Bool("plain", false, "输出不压缩的文本文件（默认 BGZF .gz）")
	zlevel := addZLevelFlag(fs)
	profFlag := fs.Bool("profile", false, "运行结束时输出性能剖析：解压块数（含重复）、读取字节、各阶段用时、峰值内存")
	cacheMB := fs.Int("cache", 0, "相邻任务共用的 BGZF 块缓存 (MB)：长读长数据、线程很多时可少解压一些边界块；0 = 关闭（默认，整文件计算时收益很小）")
	manifest := fs.String("manifest", "", "把输入指纹、完整计数规则（含默认值）、输出摘要写入此 JSON 文件，便于复核")
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace depth -i in.bam -o 前缀 [-w 窗口] [-b 区域.bed] [-g 注释.gff] [-a] [选项]")
		fmt.Fprintln(os.Stderr, "输出格式与 PanDepth 一致: #Chr Start End Length CoveredSite TotalDepth Coverage(%) MeanDepth")
		fs.PrintDefaults()
	}
	localize(fs, "depth")
	fs.Parse(args)
	if *in == "" && fs.NArg() > 0 {
		*in = fs.Arg(0)
	}
	if *in == "" || (*prefix == "" && !*stdout) {
		fs.Usage()
		return 2
	}
	if *gc && *ref == "" {
		fmt.Fprintln(os.Stderr, "错误: -c 需要用 -r 指定参考基因组")
		return 2
	}
	flt, err := ff.filter()
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if err := checkStep(*win, *step, *format == "bedgraph"); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if err := useThreads(threads); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if err := setZLevel(*zlevel); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if *profFlag {
		prof.enable()
	}
	blkCache, cacheAll = newBlockCache(int64(*cacheMB)<<20), false // boundary blocks only
	ctx, cancel := signalContext()
	defer cancel()
	t0 := time.Now()
	bf, err := OpenBam(*in)
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	defer bf.Close()
	if err := ensureIndex(ctx, bf, *threads, true); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	o := &ExportOpts{Files: []*BamFile{bf}, Bin: *win, Step: *step, WinFmt: *format, Threads: *threads, Filter: flt}
	for _, rs := range regions {
		for _, r := range splitRegionList(rs) {
			if strings.TrimSpace(r) == "" {
				continue
			}
			reg, err := bf.ParseRegion(r)
			if err != nil {
				fmt.Fprintln(os.Stderr, "错误:", err)
				return 2
			}
			o.Regions = append(o.Regions, reg)
		}
	}
	if *all {
		o.Site = 2
	} else if *covSites {
		o.Site = 1
	}
	var bedRegs []Region
	if *bed != "" {
		if bedRegs, err = ReadBed(bf, *bed); err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
	}
	// gene / transcript rows from the annotation share the BED machinery:
	// o.Bed = BED regions followed by the feature intervals of every row
	var rows []StatRow
	var group []int
	if *gff != "" {
		ft := strings.ToLower(*feature)
		if ft != "cds" && ft != "exon" {
			fmt.Fprintln(os.Stderr, "错误: -f 只能是 CDS 或 exon")
			return 2
		}
		if ft == "cds" {
			ft = "CDS"
		}
		a, err := LoadAnnotation(*gff, nil)
		if err != nil {
			fmt.Fprintln(os.Stderr, "错误: 读取注释失败:", err)
			return 1
		}
		rows = sortRowsByRef(bf, a.StatRows(allGenes(a), ft, *geneLevel))
		if len(rows) == 0 {
			fmt.Fprintf(os.Stderr, "错误: 注释中没有含 %s 特征的基因/转录本（可用 -f exon）\n", ft)
			return 1
		}
	}
	o.Bed = append(o.Bed, bedRegs...)
	missing := 0
	kept := rows[:0]
	for _, r := range rows {
		if _, ok := bf.RefID(r.Chrom); ok {
			kept = append(kept, r)
		} else {
			missing++
		}
	}
	rows = kept
	for ri, r := range rows {
		tid, _ := bf.RefID(r.Chrom)
		for _, x := range r.Ivs {
			if s, e := max(x.S, 0), min(x.E, bf.Refs[tid].Len); s < e {
				o.Bed = append(o.Bed, Region{Tid: tid, Start: s, End: e})
				group = append(group, ri)
			}
		}
	}
	if missing > 0 {
		fmt.Fprintf(os.Stderr, "提示: %d 个基因/转录本所在的染色体不在 BAM 中，已跳过\n", missing)
	}
	if *gc {
		if o.GC, err = OpenFasta(*ref); err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
	}
	// -R alone: one statistics row per region (BED statistics format)
	regionStat := len(o.Regions) > 0 && *win == 0 && o.Site == 0 && *bed == "" && *gff == ""
	if regionStat {
		bedRegs = append(bedRegs, o.Regions...)
		o.Bed = append(o.Bed, o.Regions...)
	}
	regionOnly := (*bed != "" || *gff != "" || regionStat) && *win == 0 && o.Site == 0
	o.ChrStat = len(o.Regions) == 0 && !regionOnly
	var closers []func() error
	var outputs []string
	var bedOut, geneOut io.Writer
	open := func(suffix string) io.Writer {
		if *stdout {
			return nil
		}
		ext := ".gz"
		if *plain {
			ext = ""
		}
		p := *prefix + suffix + ext
		w, cl, err := createOut(p, *plain, *threads)
		if err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			os.Exit(1)
		}
		closers = append(closers, cl)
		outputs = append(outputs, p)
		return w
	}
	if *stdout {
		switch {
		case *win > 0:
			o.WinOut = os.Stdout
		case o.Site > 0:
			o.SiteOut = os.Stdout
		case *gff != "":
			geneOut = os.Stdout
			o.ChrStat = false
		case *bed != "" || regionStat:
			bedOut = os.Stdout
			o.ChrStat = false
		default:
			o.ChrOut = os.Stdout
		}
	} else {
		if *win > 0 {
			name := ".win.stat"
			if *format == "bedgraph" {
				name = ".bedgraph"
			}
			o.WinOut = open(name)
		}
		if o.Site > 0 {
			o.SiteOut = open(".site")
		}
		if *bed != "" {
			bedOut = open(".bed.stat")
		} else if regionStat {
			bedOut = open(".region.stat")
		}
		if *gff != "" {
			geneOut = open(".gene.stat")
		}
		if o.ChrStat {
			o.ChrOut = open(".chr.stat")
		}
	}
	err = Export(ctx, o)
	if err == nil && bedOut != nil {
		err = writeBedStat(bedOut, bf, bedRegs, o.BedAcc[:len(bedRegs)])
	}
	if err == nil && geneOut != nil {
		res := make([]acc, len(rows))
		for i, a := range o.BedAcc[len(bedRegs):] {
			res[group[i]].sum += a.sum
			res[group[i]].cov += a.cov
		}
		err = writeGeneStat(geneOut, rows, res)
	}
	for _, c := range closers {
		if e := c(); err == nil {
			err = e
		}
	}
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 1
	}
	for _, p := range outputs {
		fmt.Fprintln(os.Stderr, "输出:", p)
	}
	warnUndetermined(o.NoIdent.Load(), o.MapQ255.Load(), o.NoQual.Load(), flt)
	if *manifest != "" {
		m := newManifest("depth", os.Args)
		m.addInput(bf)
		m.Policies = map[string]Policy{"policy": PolicyOf(flt, "")}
		for _, r := range o.Regions {
			m.Regions = append(m.Regions, regionInfo(bf, r, len(m.Regions)+1))
		}
		m.Params = map[string]any{"window": *win, "step": *step, "format": *format, "sites": o.Site, "bed": *bed, "annotation": *gff,
			"feature": *feature, "gene_level": *geneLevel, "gc": *gc}
		m.Counts = map[string]uint64{"identity_unknown": o.NoIdent.Load(), "mapq255": o.MapQ255.Load(), "base_quality_unknown": o.NoQual.Load()}
		for _, p := range outputs {
			m.addOutput(p, "")
		}
		if err := m.write(*manifest); err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		fmt.Fprintln(os.Stderr, "清单:", *manifest)
	}
	fmt.Fprintf(os.Stderr, "完成，用时 %.2fs（%d 线程）\n", time.Since(t0).Seconds(), *threads)
	prof.report(os.Stderr, *threads)
	return 0
}

func addZLevelFlag(fs *flag.FlagSet) *int {
	return fs.Int("zlevel", 1, "压缩输出 (.gz, BGZF) 的压缩级别 1–9：1 最快（默认）；5 使窗口统计等表格小约 1/8，但压缩慢约 4 倍。\n"+
		"逐位点深度和 compare 的逐碱基轨道用专门的编码，不受级别影响（合计比通用的级别 9 小）")
}

func setZLevel(l int) error {
	if l < 1 || l > 9 {
		return errors.New("-zlevel 应为 1–9")
	}
	bgzfLevel = l
	return nil
}

// runGUI is implemented in server.go.

func allGenes(a *Annotation) []int {
	g := make([]int, 0, len(a.Genes))
	for i := range a.Genes {
		if a.Genes[i].Start >= 0 {
			g = append(g, i)
		}
	}
	return g
}

// sortRowsByRef orders rows by BAM reference order, then position.
func sortRowsByRef(bf *BamFile, rows []StatRow) []StatRow {
	key := func(r StatRow) int {
		if t, ok := bf.RefID(r.Chrom); ok {
			return t
		}
		return 1 << 30
	}
	sort.SliceStable(rows, func(i, j int) bool {
		ki, kj := key(rows[i]), key(rows[j])
		if ki != kj {
			return ki < kj
		}
		return rows[i].Start < rows[j].Start
	})
	return rows
}

func writeBedStat(w io.Writer, bf *BamFile, regs []Region, accs []acc) error {
	bw := bufio.NewWriter(w)
	fmt.Fprintln(bw, "#Chr\tStart\tEnd\tRegionID\tLength\tCoveredSite\tTotalDepth\tCoverage(%)\tMeanDepth")
	for i, r := range regs {
		a := accs[i]
		name := bf.Refs[r.Tid].Name
		id := r.Name
		if id == "" {
			id = fmt.Sprintf("%s_%d_%d", name, r.Start+1, r.End)
		}
		L := r.End - r.Start
		fmt.Fprintf(bw, "%s\t%d\t%d\t%s\t%d\t%d\t%d\t%.2f\t%.2f\n", name, r.Start+1, r.End, id, L, a.cov, a.sum, pct(a.cov, L), ratio(a.sum, L))
	}
	return bw.Flush()
}

// writeGeneStat writes PanDepth's gene.stat format: Start/End span the
// selected features (1-based start), Length is their total length.
func writeGeneStat(w io.Writer, rows []StatRow, res []acc) error {
	bw := bufio.NewWriter(w)
	fmt.Fprintln(bw, "#Chr\tStart\tEnd\tGeneID\tLength\tCoveredSite\tTotalDepth\tCoverage(%)\tMeanDepth")
	for i, r := range rows {
		L := ivLen(r.Ivs)
		a := res[i]
		fmt.Fprintf(bw, "%s\t%d\t%d\t%s\t%d\t%d\t%d\t%.2f\t%.2f\n", r.Chrom, r.Start+1, r.End, r.ID, L, a.cov, a.sum, pct(a.cov, L), ratio(a.sum, L))
	}
	return bw.Flush()
}

func runPlot(args []string) int {
	fs := flag.NewFlagSet("plot", flag.ExitOnError)
	var ins, regs multiFlag
	fs.Var(&ins, "i", "输入 BAM（可多次，每个样本一条轨道）")
	fs.Var(&regs, "R", "要画的区域，如 chr1:1,000,000-1,200,000（可多次或逗号分隔）")
	bedF := fs.String("b", "", "BED 文件：每行画一张图，第 4 列作为图名")
	genesF := fs.String("G", "", "按基因出图：基因名/ID，逗号分隔，或 @文件（每行一个）；需要 -g")
	gff := fs.String("g", "", "基因注释 GFF3/GTF/BED：画基因轨道")
	pad := fs.Float64("pad", 0.1, "-G 时基因两侧各留出基因长度的比例")
	out := fs.String("o", "", "输出：单张图可写 x.svg / x.pdf；多张图时为目录（默认 depthtrace_plots）")
	format := fs.String("format", "", "svg 或 pdf（默认按 -o 的扩展名，否则 svg）")
	bin := fs.Int64("w", 0, "窗口大小 (bp)：图上每个点统计的范围（同 bedtools makewindows -w），并输出窗口统计 .win.txt；\n"+
		"0 = 自动（约每像素一个 bin，不输出 .win.txt）")
	step := fs.Int64("step", 0, "窗口步长 (bp)，同 bedtools makewindows -s：小于 -w 时为重叠的滑动窗口；默认等于 -w")
	style := fs.String("style", "auto", "样式: auto | area | step | line | point | pointline | bar | heat")
	smooth := fs.Int("smooth", 0, "叠加平滑曲线（移动平均点数，如 15）")
	width := fs.Int("width", 1200, "图宽（像素）")
	height := fs.Int("height", 0, "每个样本轨道的高度（像素），0 = 自动")
	layout := fs.String("layout", "stack", "stack 分轨 | overlay 叠加")
	ymode := fs.String("y", "robust", "Y 轴上限: robust（忽略少数高峰）| max | shared（各样本统一）")
	ymax := fs.Float64("ymax", 0, "固定 Y 轴上限")
	logY := fs.Bool("log", false, "对数 Y 轴")
	env := fs.String("env", "bin", "范围带: bin | base | none")
	noMean := fs.Bool("nomean", false, "不画均值线")
	theme := fs.String("theme", "light", "light | dark")
	lang := fs.String("lang", "zh", "图中文字: zh | en（PDF 固定为 en）")
	colors := fs.String("colors", "", "各样本颜色，逗号分隔，如 #257de0,#f47230")
	names := fs.String("names", "", "各样本显示名，逗号分隔（默认取 @RG SM 或文件名）")
	ref := fs.String("r", "", "参考基因组 FASTA（配合 -c 画 GC 含量轨道）")
	gc := fs.Bool("c", false, "画 GC 含量轨道（需要 -r）")
	title := fs.String("title", "", "图下方的说明文字（默认为区域和过滤条件）")
	text := fs.String("text", "auto", "同时输出每张图所有碱基的深度（含 0）: auto（区域 ≤1 Mb 写 .depth.txt，\n"+
		"更长写 .depth.txt.gz）| txt | gz | no")
	zlevel := addZLevelFlag(fs)
	profFlag := fs.Bool("profile", false, "运行结束时输出性能剖析（解压块数、缓存命中、各阶段用时、峰值内存）")
	cacheMB := fs.Int("cache", 64, "解压块缓存 (MB)：多张图的区域重叠或很近时，不再重复解压同一 BGZF 块（区域互不相干时不使用）；0 = 关闭")
	ff := addFilterFlags(fs)
	threads := addThreadsFlag(fs)
	fs.Usage = func() {
		fmt.Fprintln(os.Stderr, "用法: depthtrace plot -i a.bam [-i b.bam] (-R 区域 | -b 区域.bed | -G 基因 -g 注释.gff) [-o 输出] [选项]")
		fmt.Fprintln(os.Stderr, "例:   depthtrace plot -i a.bam -i b.bam -R chr1:1M-2M -o fig.svg")
		fmt.Fprintln(os.Stderr, "      depthtrace plot -i a.bam -g genes.gff3 -G TP53,BRCA1 -style point -smooth 15 -o figs/")
		fs.PrintDefaults()
	}
	localize(fs, "plot")
	fs.Parse(args)
	ins = append(ins, fs.Args()...)
	if len(ins) == 0 || (len(regs) == 0 && *bedF == "" && *genesF == "") {
		fs.Usage()
		return 2
	}
	okStyle := map[string]bool{"auto": true, "area": true, "step": true, "line": true, "point": true, "pointline": true, "bar": true, "heat": true}
	if !okStyle[*style] {
		fmt.Fprintln(os.Stderr, "错误: 未知样式", *style)
		return 2
	}
	if *gc && *ref == "" {
		fmt.Fprintln(os.Stderr, "错误: -c 需要用 -r 指定参考基因组")
		return 2
	}
	flt, err := ff.filter()
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if *theme != "dark" {
		*theme = "light"
	}
	if *lang != "en" {
		*lang = "zh"
	}
	ctx, cancel := signalContext()
	defer cancel()
	if err := useThreads(threads); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if err := setZLevel(*zlevel); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	if *profFlag {
		prof.enable()
	}
	o := &plotOpts{Bin: *bin, Step: *step, Style: *style, Smooth: *smooth, Width: max(*width, 400), TrackH: *height, Layout: *layout,
		YMode: *ymode, YMax: *ymax, Log: *logY, Env: *env, MeanLine: !*noMean, Theme: *theme, Lang: *lang, Threads: *threads,
		Filter: flt}
	for _, p := range ins {
		bf, err := OpenBam(p)
		if err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		defer bf.Close()
		if err := ensureIndex(ctx, bf, *threads, true); err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		o.Files = append(o.Files, bf)
	}
	if *colors != "" {
		o.Colors = strings.Split(*colors, ",")
	}
	if *names != "" {
		o.Labels = strings.Split(*names, ",")
	}
	f0 := o.Files[0]
	if *gff != "" {
		if o.Annot, err = LoadAnnotation(*gff, nil); err != nil {
			fmt.Fprintln(os.Stderr, "错误: 读取注释失败:", err)
			return 1
		}
	}
	if *gc {
		if o.Fasta, err = OpenFasta(*ref); err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
	}
	var regions []plotRegion
	for _, rs := range regs {
		for _, r := range splitRegionList(rs) {
			if r = strings.TrimSpace(r); r == "" {
				continue
			}
			reg, err := f0.ParseRegion(r)
			if err != nil {
				fmt.Fprintln(os.Stderr, "错误:", err)
				return 2
			}
			regions = append(regions, plotRegion{Tid: reg.Tid, Start: reg.Start, End: reg.End, Name: r})
		}
	}
	if *bedF != "" {
		bed, err := ReadBed(f0, *bedF)
		if err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
		for _, r := range bed {
			name := r.Name
			if name == "" {
				name = fmt.Sprintf("%s:%d-%d", f0.Refs[r.Tid].Name, r.Start+1, r.End)
			}
			regions = append(regions, plotRegion{Tid: r.Tid, Start: r.Start, End: r.End, Name: name})
		}
	}
	if *genesF != "" {
		if o.Annot == nil {
			fmt.Fprintln(os.Stderr, "错误: -G 需要用 -g 指定注释文件")
			return 2
		}
		var list []string
		if strings.HasPrefix(*genesF, "@") {
			b, err := os.ReadFile((*genesF)[1:])
			if err != nil {
				fmt.Fprintln(os.Stderr, "错误:", err)
				return 1
			}
			list = strings.Fields(string(b))
		} else {
			list = strings.Split(*genesF, ",")
		}
		for _, q := range list {
			if q = strings.TrimSpace(q); q == "" {
				continue
			}
			hits := o.Annot.Search(q, 1)
			if len(hits) == 0 || (!strings.EqualFold(q, o.Annot.Genes[hits[0]].Name) && !strings.EqualFold(q, o.Annot.Genes[hits[0]].ID) && !o.isTx(q, hits[0])) {
				fmt.Fprintf(os.Stderr, "提示: 注释中找不到基因 %s，已跳过\n", q)
				continue
			}
			g := &o.Annot.Genes[hits[0]]
			tid, ok := f0.RefID(g.Chrom)
			if !ok {
				fmt.Fprintf(os.Stderr, "提示: BAM 中没有 %s 所在的 %s，已跳过\n", q, g.Chrom)
				continue
			}
			p := int64(math.Max(100, float64(g.End-g.Start)*(*pad)))
			regions = append(regions, plotRegion{Tid: tid, Start: max(0, g.Start-p), End: min(f0.Refs[tid].Len, g.End+p), Name: g.Name, HL: g.ID})
		}
	}
	if len(regions) == 0 {
		fmt.Fprintln(os.Stderr, "错误: 没有可画的区域")
		return 1
	}
	blkCache, cacheAll = nil, false
	if shareBlocks(f0, regions) {
		blkCache, cacheAll = newBlockCache(int64(*cacheMB)<<20), true
	}
	ext := strings.ToLower(*format)
	if ext == "" {
		ext = "svg"
		if strings.HasSuffix(strings.ToLower(*out), ".pdf") {
			ext = "pdf"
		}
	}
	if ext != "svg" && ext != "pdf" {
		fmt.Fprintln(os.Stderr, "错误: -format 只能是 svg 或 pdf")
		return 2
	}
	switch *text {
	case "auto", "txt", "gz", "no":
	default:
		fmt.Fprintln(os.Stderr, "错误: -text 只能是 auto、txt、gz 或 no")
		return 2
	}
	if err := checkStep(*bin, *step, false); err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	lo := strings.ToLower(*out)
	single := len(regions) == 1 && (strings.HasSuffix(lo, ".svg") || strings.HasSuffix(lo, ".pdf"))
	dir := *out
	if !single {
		if dir == "" {
			if len(regions) == 1 {
				dir = "."
			} else {
				dir = "depthtrace_plots"
			}
		}
		if err := os.MkdirAll(dir, 0o755); err != nil {
			fmt.Fprintln(os.Stderr, "错误:", err)
			return 1
		}
	}
	t0 := time.Now()
	n := len(regions)
	written, texts, wins := make([]string, n), make([]string, n), make([]string, n)
	var noIdent, mapq255, noQual uint64
	// Figures run in parallel (each decodes its region once for the figure,
	// the per-base text and the window statistics); many small regions use
	// all threads, a few large ones split the threads between them.
	conc := min(*threads, n)
	inner := max(1, *threads/conc)
	oo := *o
	oo.Threads = inner
	type figOut struct {
		pd   *plotData
		path string
		err  error
	}
	outs := make([]chan figOut, n)
	for i := range outs {
		outs[i] = make(chan figOut, 1)
	}
	ctx2, cancel2 := context.WithCancel(ctx)
	defer cancel2()
	sem := make(chan struct{}, conc)
	go func() {
		for i, r := range regions {
			select {
			case sem <- struct{}{}:
			case <-ctx2.Done():
				for ; i < n; i++ {
					outs[i] <- figOut{err: ctx2.Err()}
				}
				return
			}
			go func(i int, r plotRegion) {
				defer func() { <-sem }()
				path := *out
				if !single {
					name := safeName(r.Name)
					if n > 1 {
						name = fmt.Sprintf("%03d_%s", i+1, name)
					}
					path = filepath.Join(dir, name+"."+ext)
				}
				base := strings.TrimSuffix(path, filepath.Ext(path))
				var ff figureFiles
				if oo.Bin > 0 { // window statistics (-w); sliding windows also redraw the figure
					st := oo.Step
					if st <= 0 {
						st = oo.Bin
					}
					ff.winGz = windowCount(r.Start, r.End, oo.Bin, st) > 1_000_000
					ff.win = base + ".win.txt"
					if ff.winGz {
						ff.win += ".gz"
					}
				}
				if *text != "no" {
					ff.siteGz = *text == "gz" || (*text == "auto" && r.End-r.Start > 1_000_000)
					ff.site = base + ".depth.txt"
					if ff.siteGz {
						ff.site += ".gz"
					}
				}
				pd, err := computeFigure(ctx2, &oo, r, ff)
				if err == nil {
					lang := oo.Lang
					if ext == "pdf" {
						lang = "en"
					}
					tt := *title
					if tt == "" {
						tt = plotTitle(&oo, pd, r.Name, lang)
					}
					err = os.WriteFile(path, renderPlot(&oo, pd, tt, r.HL, ext), 0o644)
				}
				wins[i], texts[i] = ff.win, ff.site
				outs[i] <- figOut{pd: pd, path: path, err: err}
			}(i, r)
		}
	}()
	for i := range regions {
		fo := <-outs[i]
		if fo.err != nil {
			cancel2()
			fmt.Fprintln(os.Stderr, "错误:", fo.err)
			return 1
		}
		for _, t := range fo.pd.tracks {
			noIdent += t.stats.NoIdent
			mapq255 += t.stats.MapQ255
			noQual += t.stats.NoQual
		}
		written[i] = fo.path
		fmt.Fprintf(os.Stderr, "[%d/%d] %s\n", i+1, n, strings.Join(slices.DeleteFunc([]string{fo.path, wins[i], texts[i]}, func(s string) bool { return s == "" }), "  "))
	}
	if !single && len(regions) > 1 {
		var b strings.Builder
		b.WriteString(`<!doctype html><meta charset="utf-8"><title>DepthTrace plots</title><style>body{font-family:system-ui,sans-serif;margin:20px;background:#f6f6f6}figure{background:#fff;margin:0 0 16px;padding:8px;border:1px solid #ddd;border-radius:8px}img{max-width:100%}figcaption{color:#555;font-size:13px;margin-bottom:6px}</style>` + "\n")
		for i, p := range written {
			rel := filepath.Base(p)
			link := ""
			if wins[i] != "" {
				link += fmt.Sprintf(` · <a href="%s">窗口统计</a>`, xmlEsc(filepath.Base(wins[i])))
			}
			if texts[i] != "" {
				link += fmt.Sprintf(` · <a href="%s">逐碱基深度</a>`, xmlEsc(filepath.Base(texts[i])))
			}
			if ext == "svg" {
				fmt.Fprintf(&b, `<figure><figcaption>%d. %s%s</figcaption><img src="%s" loading="lazy"></figure>`+"\n", i+1, xmlEsc(regions[i].Name), link, xmlEsc(rel))
			} else {
				fmt.Fprintf(&b, `<figure><figcaption>%d. <a href="%s">%s</a>%s</figcaption></figure>`+"\n", i+1, xmlEsc(rel), xmlEsc(regions[i].Name), link)
			}
		}
		os.WriteFile(filepath.Join(dir, "index.html"), []byte(b.String()), 0o644)
		fmt.Fprintf(os.Stderr, "总览: %s\n", filepath.Join(dir, "index.html"))
	}
	warnUndetermined(noIdent, mapq255, noQual, o.Filter)
	fmt.Fprintf(os.Stderr, "完成，共 %d 张图，用时 %.2fs\n", len(written), time.Since(t0).Seconds())
	prof.report(os.Stderr, *threads)
	return 0
}
