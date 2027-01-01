package main

// recipe: the closest command lines of other depth tools for a counting
// policy, with every rule that has no exact counterpart named. The option
// meanings follow the tools' documentation and source, and
// testdata/test_tools.py runs the tools themselves (samtools 327f095, mosdepth
// 0.3.15, PanDepth 2.26) and checks every position; bench/crosscheck.py
// does the same for a recipe on the user's data.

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
	samtoolsVer = "samtools depth 327f095" // the development version after 1.25
	mosdepthVer = "mosdepth 0.3.15"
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
	// samtools depth starts from 1796: -g takes bits away from it, -G adds some
	if gone := 1796 &^ excl; gone != 0 {
		st = append(st, "-g", fmt.Sprint(gone))
	}
	if excl != 1796 && excl&^1796 != 0 {
		st = append(st, "-G", fmt.Sprint(excl))
	}
	sam := "✓（默认）"
	if len(st) > 0 {
		sam = "✓ " + strings.Join(st, " ")
	}
	add(recipeRow{"排除 flag（任一位）", fmt.Sprintf("%d%s", p.ExcludeFlags, exNote), sam, "✓ -F " + ex, "✓ -x " + ex})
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
		switch p.BaseQualUnknown {
		case "drop":
			add(recipeRow{"无碱基质量（QUAL *）", "去除", "✗ 全部碱基计入（SEQ 也为 * 时不计）", "✗", "✗"})
		case "noseq":
			add(recipeRow{"无碱基质量（QUAL *）", "保留，全部碱基计入；SEQ 也为 * 时去除", "✓ 相同（发布版见下）", "—", "—"})
		default:
			add(recipeRow{"无碱基质量（QUAL *）", "保留，全部碱基计入", "≈ 同样计入；但 SEQ 也为 * 的记录一个碱基都不计（-noqual noseq 与它相同）", "—", "—"})
		}
	}
	if p.CountDeletions {
		sam := "✓ -J"
		if p.MinBaseQuality > 0 {
			sam = "≈ -J（同时设 -q 时，D 只有在后一个碱基达到质量门槛时才计）"
		}
		add(recipeRow{"缺失 D 计入", "是", sam, "✗ 默认不计 D；-x 会连同 N 一起计入且不校正重叠", "✗ 无此选项"})
		st = append(st, "-J")
	} else {
		add(recipeRow{"缺失 D 计入", "否", "✓（默认）", "✓ 默认（不用 -x）只计 M/=/X", "✓ 只计 M/=/X"})
	}
	if p.MateOverlapOnce && p.MateOverlapRule == "first" {
		sam := "✓ -s"
		if excl&0x800 == 0 {
			sam = "≈ -s（只按名字配对，补充比对 0x800 也参与；加上 P 后逐位点相同）"
		}
		add(recipeRow{"配对重叠只计先到的一端", "是（后一端在前一端结束之前一律不计）", sam, "✗ 默认只去掉前一端实际计入的碱基", "✗ 无此选项"})
		st = append(st, "-s")
	} else if p.MateOverlapOnce {
		add(recipeRow{"配对重叠计一次", "是（先出现的一端保留它实际计入的碱基）", "≈ -s（后一端在前一端结束之前一律不计，前一端在那里是 D、N 或低质量碱基时也不计；DepthTrace 的 s=first 与它相同）",
			"≈ 默认即校正重叠（不用 -x），但只对 flag 0x2 的 proper pair", "✗ 无此选项"})
		st = append(st, "-s")
	} else {
		add(recipeRow{"配对重叠计一次", "否", "✓（默认）", "✗ 默认校正重叠，只有 -x 关闭（但 -x 也不看 CIGAR）", "✓ 不校正重叠"})
	}
	if p.Unique {
		add(recipeRow{"唯一比对", "是（NH、XS/AS、X0、XT 与 MAPQ>0）", "✗", "✗", "✗"})
	}
	if p.Primary {
		add(recipeRow{"最优比对", "是", "✓ 已并入 -G", "✓ 已并入 -F", "✓ 已并入 -x"})
	}
	if p.MinIdentity > 0 {
		add(recipeRow{"一致度 ≥", fmt.Sprint(p.MinIdentity), "✗", "✗", "✗"})
	}
	if p.MinAlignedLength > 0 {
		l := fmt.Sprint(p.MinAlignedLength)
		add(recipeRow{"比对长度 ≥", l + " bp（read 上参与比对的碱基）", "✓ -l " + l, "✗", "✗"})
		st = append(st, "-l", l)
	}
	return rows, st, md, pd
}

func runRecipe(args []string) int {
	fs := flag.NewFlagSet("recipe", flag.ExitOnError)
	pol := fs.String("A", "default", "计数规则：JSON 文件或简写（如 \"q=20,s,J\"）")
	in := fs.String("i", "in.bam", "写进命令行的 BAM 或 CRAM 路径")
	ref := fs.String("r", "ref.fa", "写进命令行的参考基因组 FASTA（输入为 CRAM 时）")
	reg := fs.String("R", "chr1:1-1000000", "写进命令行的区域（1-based 闭区间）")
	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `用法: depthtrace recipe -A 规则 [-i in.bam] [-R 区域]

把一套计数规则对应到其他深度工具的选项，并写出可直接运行的命令；没有对应选项的条件逐项列出。
对照依据各工具的文档、源码和实测（%s、%s、%s，testdata/test_tools.py）；在你的数据上用 bench/crosscheck.py 逐位点核对。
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
		printError(err)
		return 2
	}
	writeRecipe(textOut, p, *in, *reg, *ref)
	return 0
}

func writeRecipe(w io.Writer, p Policy, in, reg, ref string) {
	rows, st, md, pd := recipeFor(p)
	mine, check := policyFlags(p), ""
	cram := strings.HasSuffix(strings.ToLower(in), ".cram")
	in, ref = shellQuote(in), shellQuote(ref)
	if cram { // mosdepth insists on it; the others use it for rules that look at the sequence
		check = " --fasta " + ref
		st = append([]string{"--reference", ref}, st...)
		md = append([]string{"-f", ref}, md...)
		pd = append([]string{"-r", ref}, pd...)
		if p.MinIdentity > 0 {
			mine += " -r " + ref
		}
	}
	fmt.Fprintf(w, "# 规则: %s\n# %s\n\n", p.String(), countingContract)
	fmt.Fprintf(w, "%-22s\t%-26s\t%s\t%s\t%s\n", "条件", "depthtrace", samtoolsVer, mosdepthVer, pandepthVer)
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
	reg, chrom = shellQuote(reg), shellQuote(chrom) // names such as HLA-A*01:01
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
	fmt.Fprintf(w, "depthtrace depth -i %s -R %s -a -stdout %s\n", in, reg, mine)
	fmt.Fprintf(w, "%s %s%s\n", strings.Join(append([]string{"samtools depth -a -r", reg}, st...), " "), in, unmatched(func(r recipeRow) string { return r.samtools }))
	if same, no := likeSamtools(p); len(no) > 0 {
		fmt.Fprintf(w, "# 没有与这条 samtools 命令逐位点相同的 DepthTrace 规则: %s\n", strings.Join(no, "、"))
	} else if f := policyFlags(same); f != mine {
		fmt.Fprintf(w, "# 与这条 samtools 命令逐位点相同的 DepthTrace 选项: %s\n", f)
	} else {
		fmt.Fprintf(w, "# 这两条命令的结果逐位点相同\n")
	}
	fmt.Fprintf(w, "# 以上按 samtools 1.25 之后的开发版 327f095 实测")
	if p.MinBaseQuality > 0 { // the check for the end of the qualities is newer than 1.25
		fmt.Fprintf(w, "；1.24 和 1.25 的 -q 对没有 SEQ 的记录会把后面的标签当成质量值，在这些记录处结果不定")
	}
	fmt.Fprintln(w)
	bed := "region.bed"
	if s != "" {
		fmt.Fprintf(w, "printf '%%s\\t%%d\\t%%s\\n' %s $((%s-1)) %s > %s\n", chrom, s, e, bed)
	}
	fmt.Fprintf(w, "# mosdepth 的逐位点结果在 out.per-base.bed.gz（0-based 区段）\n")
	fmt.Fprintf(w, "mosdepth -c %s -b %s %s out %s%s\n", chrom, bed, strings.Join(md, " "), in,
		unmatched(func(r recipeRow) string { return r.mosdepth }))
	fmt.Fprintf(w, "# PanDepth 给出区域统计（列同 depthtrace depth 的默认输出），不给逐位点结果\n")
	if s != "" {
		fmt.Fprintf(w, "# PanDepth 2.26 把 BED 的起点当作从 1 开始（用标准 BED 会多算前面一个碱基），所以单独写一份\n")
		bed = "region.pandepth.bed"
		fmt.Fprintf(w, "printf '%%s\\t%%s\\t%%s\\n' %s %s %s > %s\n", chrom, s, e, bed)
	}
	fmt.Fprintf(w, "pandepth -i %s -b %s %s -o out%s\n", in, bed, strings.Join(pd, " "),
		unmatched(func(r recipeRow) string { return r.pd }))
	fmt.Fprintf(w, "\n# 逐位点核对: python3 bench/crosscheck.py --bam %s%s --region %s --policy '%s'\n", in, check, reg, policySpec(p))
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
	if p.MateOverlapOnce && p.MateOverlapRule != "" {
		b = append(b, "-s="+p.MateOverlapRule)
	} else if p.MateOverlapOnce {
		b = append(b, "-s")
	}
	if p.MinBaseQuality > 0 {
		b = append(b, "-bq", fmt.Sprint(p.MinBaseQuality))
	}
	if p.BaseQualUnknown == "drop" || p.BaseQualUnknown == "noseq" {
		b = append(b, "-noqual", p.BaseQualUnknown)
	}
	return strings.Join(b, " ")
}
