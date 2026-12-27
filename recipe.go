package main

// recipe: the closest command lines of other depth tools for a counting
// policy, with every rule that has no exact counterpart named. The option
// meanings follow the tools' own documentation (samtools depth 1.25,
// mosdepth 0.3.11, PanDepth 2.26); bench/crosscheck.py checks a recipe
// position by position on real data.

import (
	"flag"
	"fmt"
	"io"
	"os"
	"strings"
)

type recipeRow struct {
	rule                   string
	value                  string
	samtools, mosdepth, pd string // "✓ option", "≈ option (note)", "✗ (note)"
}

const (
	samtoolsVer = "samtools depth 1.25"
	mosdepthVer = "mosdepth 0.3.11"
	pandepthVer = "PanDepth 2.26"
)

// recipeFor maps a policy onto the options of the other tools.
func recipeFor(p Policy) (rows []recipeRow, st, md, pd []string) {
	excl := p.ExcludeFlags
	if p.Primary {
		excl |= 0x900
	}
	add := func(r recipeRow) { rows = append(rows, r) }
	ex := fmt.Sprint(excl)
	exNote := ""
	if p.Primary && p.ExcludeFlags&0x900 != 0x900 {
		exNote = "；最优比对另排除 0x100、0x800"
	}
	add(recipeRow{"排除 flag（任一位）", fmt.Sprintf("%d%s", p.ExcludeFlags, exNote), "✓ -G " + ex, "✓ -F " + ex, "✓ -x " + ex})
	st = append(st, "-G", ex)
	md = append(md, "-F", ex)
	pd = append(pd, "-x", ex)
	if p.RequireFlags != 0 {
		r := recipeRow{"必需 flag（全部位）", fmt.Sprint(p.RequireFlags), fmt.Sprintf("✓ --require-flags %d", p.RequireFlags), "", "✗ 无此选项"}
		if p.RequireFlags&(p.RequireFlags-1) == 0 { // one bit: "any" equals "all"
			r.mosdepth = fmt.Sprintf("✓ -i %d", p.RequireFlags)
			md = append(md, "-i", fmt.Sprint(p.RequireFlags))
		} else {
			r.mosdepth = fmt.Sprintf("✗ -i 为“任一位”（这里要求全部 %d）", p.RequireFlags)
		}
		st = append(st, "--require-flags", fmt.Sprint(p.RequireFlags))
		add(r)
	}
	if p.MinMapQ > 0 {
		q := fmt.Sprint(p.MinMapQ)
		add(recipeRow{"MAPQ ≥", q, "✓ -Q " + q, "✓ -Q " + q, "✓ -q " + q})
		st = append(st, "-Q", q)
		md = append(md, "-Q", q)
		pd = append(pd, "-q", q)
		if p.MapQ255 == "drop" {
			add(recipeRow{"MAPQ=255", "去除", "✗ 255 按数值通过", "✗ 255 按数值通过", "✗ 255 按数值通过"})
		}
	}
	if p.MinBaseQuality > 0 {
		b := fmt.Sprint(p.MinBaseQuality)
		add(recipeRow{"碱基质量 ≥", b, "✓ -q " + b, "✗ 无此选项", "✗ 无此选项"})
		st = append(st, "-q", b)
		if p.BaseQualUnknown == "drop" {
			add(recipeRow{"无碱基质量（QUAL *）", "去除", "✗ 文档未说明", "✗", "✗"})
		} else {
			add(recipeRow{"无碱基质量（QUAL *）", "保留，全部碱基计入", "≈ 文档未说明，需逐位点核对", "—", "—"})
		}
	}
	if p.CountDeletions {
		add(recipeRow{"缺失 D 计入", "是", "✓ -J", "✗ 默认不计 D；-x 会连同 N 一起计入且不校正重叠", "✗ 无此选项"})
		st = append(st, "-J")
	} else {
		add(recipeRow{"缺失 D 计入", "否", "✓（默认）", "≈ 默认（不用 -x）只计 M/=/X，需核对", "≈ 文档未说明，需核对"})
	}
	if p.MateOverlapOnce {
		add(recipeRow{"配对重叠计一次", "是（先出现的一端保留）", "≈ -s（重叠部分只计第一条 read；任何成对 read 都参与）",
			"≈ 默认即校正重叠（不用 -x）", "✗ 无此选项"})
		st = append(st, "-s")
	} else {
		add(recipeRow{"配对重叠计一次", "否", "✓（默认）", "✗ 默认校正重叠，只有 -x 关闭（但 -x 也不看 CIGAR）", "≈ 文档未说明，需核对"})
	}
	if p.Unique {
		add(recipeRow{"唯一比对", "是（NH、XS/AS、X0、XT 与 MAPQ>0）", "✗", "✗", "✗"})
	}
	if p.Primary {
		add(recipeRow{"最优比对", "是", "✓ 已并入 -G（0x900）", "✓ 已并入 -F", "✓ 已并入 -x"})
	}
	if p.MinIdentity > 0 {
		add(recipeRow{"一致度 ≥", fmt.Sprint(p.MinIdentity), "✗", "✗", "✗"})
	}
	if p.MinAlignedLength > 0 {
		l := fmt.Sprint(p.MinAlignedLength)
		add(recipeRow{"比对长度 ≥", l + " bp（read 上参与比对的碱基）", "≈ -l " + l + "（按 SEQ 长度减软剪切；SEQ 为 * 时不同）", "✗", "✗"})
		st = append(st, "-l", l)
	}
	return rows, st, md, pd
}

func runRecipe(args []string) int {
	fs := flag.NewFlagSet("recipe", flag.ExitOnError)
	pol := fs.String("A", "default", "计数规则：JSON 文件或简写（如 \"q=20,s,J\"）")
	in := fs.String("i", "in.bam", "写进命令行的 BAM 路径")
	reg := fs.String("R", "chr1:1-1000000", "写进命令行的区域（1-based 闭区间）")
	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `用法: depthtrace recipe -A 规则 [-i in.bam] [-R 区域]

把一套计数规则对应到其他深度工具的选项，并写出可直接运行的命令；没有对应选项的条件逐项列出。
对照依据各工具文档（%s、%s、%s）；同一规则下逐位点是否一致，用 bench/crosscheck.py 在你的数据上核对。
`, samtoolsVer, mosdepthVer, pandepthVer)
		fs.PrintDefaults()
	}
	localize(fs, "recipe")
	fs.Parse(args)
	p, err := ParsePolicy(*pol, "A")
	if err == nil {
		var f Filter
		if f, err = p.Filter(); err == nil {
			p = PolicyOf(f, p.Name)
		}
	}
	if err != nil {
		fmt.Fprintln(os.Stderr, "错误:", err)
		return 2
	}
	writeRecipe(os.Stdout, p, *in, *reg)
	return 0
}

func writeRecipe(w io.Writer, p Policy, in, reg string) {
	rows, st, md, pd := recipeFor(p)
	fmt.Fprintf(w, "# 规则: %s\n# %s\n\n", p.String(), countingContract)
	fmt.Fprintf(w, "%-22s\t%-26s\t%s\t%s\t%s\n", "条件", "DepthTrace", samtoolsVer, mosdepthVer, pandepthVer)
	for _, r := range rows {
		fmt.Fprintf(w, "%-22s\t%-26s\t%s\t%s\t%s\n", r.rule, r.value, r.samtools, r.mosdepth, r.pd)
	}
	reg = strings.ReplaceAll(reg, ",", "")
	chrom, s, e := reg, "", ""
	if i := strings.LastIndexByte(reg, ':'); i > 0 {
		chrom = reg[:i]
		if j := strings.IndexByte(reg[i+1:], '-'); j > 0 {
			s, e = reg[i+1:i+1+j], reg[i+2+j:]
		}
	}
	unmatched := func(col func(recipeRow) string) string {
		var x []string
		for _, r := range rows {
			if strings.HasPrefix(col(r), "✗") {
				x = append(x, r.rule)
			}
		}
		if len(x) == 0 {
			return ""
		}
		return "  # 无对应选项: " + strings.Join(x, "、")
	}
	fmt.Fprintf(w, "\n# 逐位点深度（含 0）\n")
	fmt.Fprintf(w, "depthtrace depth -i %s -R %s -a -stdout %s\n", in, reg, policyFlags(p))
	fmt.Fprintf(w, "samtools depth -a -r %s %s %s%s\n", reg, strings.Join(st, " "), in, unmatched(func(r recipeRow) string { return r.samtools }))
	bed := "region.bed"
	if s != "" {
		fmt.Fprintf(w, "printf '%%s\\t%%d\\t%%s\\n' %s $((%s-1)) %s > %s\n", chrom, s, e, bed)
	}
	fmt.Fprintf(w, "# mosdepth 的逐位点结果在 out.per-base.bed.gz（0-based 区段）\n")
	fmt.Fprintf(w, "mosdepth -c %s -b %s %s out %s%s\n", chrom, bed, strings.Join(md, " "), in,
		unmatched(func(r recipeRow) string { return r.mosdepth }))
	fmt.Fprintf(w, "# PanDepth 给出区域统计（列同 depthtrace depth 的默认输出），不给逐位点结果\n")
	fmt.Fprintf(w, "pandepth -i %s -b %s %s -o out%s\n", in, bed, strings.Join(pd, " "),
		unmatched(func(r recipeRow) string { return r.pd }))
	fmt.Fprintf(w, "\n# 逐位点核对: python3 bench/crosscheck.py --bam %s --region %s --policy '%s'\n", in, reg, policySpec(p))
}

// policyFlags writes a policy as depthtrace depth options.
func policyFlags(p Policy) string {
	var b []string
	if p.ExcludeFlags != 1796 {
		b = append(b, "-x", fmt.Sprint(p.ExcludeFlags))
	}
	if p.RequireFlags != 0 {
		b = append(b, "-incl", fmt.Sprint(p.RequireFlags))
	}
	if p.MinMapQ > 0 {
		b = append(b, "-q", fmt.Sprint(p.MinMapQ))
	}
	if p.MapQ255 == "drop" {
		b = append(b, "-mapq255", "drop")
	}
	if p.Unique {
		b = append(b, "-u")
	}
	if p.Primary {
		b = append(b, "-P")
	}
	if p.MinIdentity > 0 {
		b = append(b, "-minid", fmt.Sprint(p.MinIdentity))
	}
	if p.IdentityUnknown == "drop" {
		b = append(b, "-noid", "drop")
	}
	if p.MinAlignedLength > 0 {
		b = append(b, "-minlen", fmt.Sprint(p.MinAlignedLength))
	}
	if p.CountDeletions {
		b = append(b, "-J")
	}
	if p.MateOverlapOnce {
		b = append(b, "-s")
	}
	if p.MinBaseQuality > 0 {
		b = append(b, "-bq", fmt.Sprint(p.MinBaseQuality))
	}
	if p.BaseQualUnknown == "drop" {
		b = append(b, "-noqual", "drop")
	}
	return strings.Join(b, " ")
}
