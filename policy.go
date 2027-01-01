package main

// Counting policies: a versioned, explicit form of Filter that is saved with
// results (manifest.json) and given to `compare` as A and B. Every field is
// written out, defaults included, so a result can be recomputed exactly.

import (
	"bytes"
	"encoding/json"
	"errors"
	"fmt"
	"math"
	"os"
	"strconv"
	"strings"
)

const (
	// Format and contract identifiers keep the name they were introduced
	// under (the tool was called bamdepth, then deptrace): they change when
	// the format or the counting rules change, not when the tool is renamed.
	policyFormat = "deptrace-policy/1"
	// countingContract names the counting semantics (README, "计数规则").
	// It changes whenever a default or a definition changes.
	countingContract = "deptrace-counting/3"
)

func knownPolicyFormat(f string) bool {
	switch f {
	case "", policyFormat, "bamdepth-policy/1", "depthtrace-policy/1":
		return true
	}
	return false
}

type Policy struct {
	Format           string  `json:"format"`
	Name             string  `json:"name,omitempty"`
	ExcludeFlags     int     `json:"exclude_flags"`        // records with any of these FLAG bits are excluded
	RequireFlags     int     `json:"require_flags"`        // records must have all of these bits
	MinMapQ          int     `json:"min_mapq"`             // MAPQ >= this
	MapQ255          string  `json:"mapq255"`              // keep | drop: MAPQ 255 (unavailable) while a MAPQ threshold applies
	Unique           bool    `json:"unique"`               // only the read's single best placement
	Primary          bool    `json:"primary"`              // exclude secondary and supplementary records
	MinIdentity      float64 `json:"min_identity"`         // gap-compressed identity, 0..1
	IdentityUnknown  string  `json:"identity_unknown"`     // keep | drop: reads whose identity cannot be computed
	MinAlignedLength int     `json:"min_aligned_length"`   // M/I/=/X bases
	CountDeletions   bool    `json:"count_deletions"`      // CIGAR D counts as covered
	MateOverlapOnce  bool    `json:"mate_overlap_once"`    // bases covered by both mates count once
	MinBaseQuality   int     `json:"min_base_quality"`     // M/=/X bases with quality >= this count (D unaffected)
	BaseQualUnknown  string  `json:"base_quality_unknown"` // keep | drop | noseq (only those without SEQ): reads without qualities (QUAL "*") while min_base_quality > 0
	// "first" while mate_overlap_once: the later mate counts nothing before the
	// end of the earlier one (samtools depth -s); empty: nothing that the
	// earlier one counts
	MateOverlapRule string `json:"mate_overlap_rule,omitempty"`
}

// overlapRule is the value of the item s of a rule: true, false or first.
func (p *Policy) overlapRule() string {
	if p.MateOverlapOnce && p.MateOverlapRule != "" {
		return p.MateOverlapRule
	}
	return strconv.FormatBool(p.MateOverlapOnce)
}

func keepDrop(drop bool) string {
	if drop {
		return "drop"
	}
	return "keep"
}

// caseDefinitions states, in every manifest, how the records and positions are
// counted on which depth programs differ.
func caseDefinitions() map[string]string {
	return map[string]string{
		"missing_sequence": "没有序列（SEQ 为 *，多为次要比对）的记录按 CIGAR 计数，与有序列的记录相同；它也没有碱基质量，设置碱基质量门槛时按 missing_quality 处理",
		"missing_quality": "没有碱基质量（QUAL 为 *）的记录只在设置碱基质量门槛时特殊：keep（默认）计入全部 M/=/X 碱基，drop 整条去除，noseq 只去除连 SEQ 也没有的记录" +
			"（samtools depth -q 的做法）；符合其余条件的条数记在 counts 的 base_quality_unknown",
		"deletions": "CIGAR D 只在规则计入缺失（J）时计入，没有碱基，不看碱基质量门槛（samtools depth -J -q 看缺失后面一个碱基的质量）；N、I、S、H、P 从不计入",
		"mate_overlap_once": "s：两端都是主比对、互相指向对方的一对记录，后出现的一端不再计入先出现的一端已经计入的位置，先出现的一端在某处是缺失、剪接或低质量碱基时后一端照常计入；" +
			"s=first（mate_overlap_rule 为 first）：后出现的一端在先出现的一端结束之前一律不计（samtools depth -s 的做法）",
		"supplementary": "补充比对（0x800）默认计入，不参与配对重叠去重；P 去除次要比对和补充比对（samtools depth -s 只按名字配对，补充比对也参与）",
	}
}

// likeSamtools returns the policy whose depth equals that of the samtools
// command of the recipe at every position, or what stands in the way.
func likeSamtools(p Policy) (Policy, []string) {
	var no []string
	add := func(on bool, what string) {
		if on {
			no = append(no, what)
		}
	}
	excl := p.ExcludeFlags
	if p.Primary {
		excl |= 0x900
	}
	add(p.Unique, "唯一比对")
	add(p.MinIdentity > 0, "一致度")
	add(p.MinMapQ > 0 && p.MapQ255 == "drop", "去除 MAPQ=255")
	add(p.MinBaseQuality > 0 && p.BaseQualUnknown == "drop", "去除无碱基质量")
	add(p.MinBaseQuality > 0 && p.CountDeletions, "缺失 D 与碱基质量门槛同时用")
	add(p.MateOverlapOnce && excl&0x900 != 0x900, "配对重叠去重时计入补充比对或次要比对（加上 P 即可相同）")
	if p.MateOverlapOnce {
		p.MateOverlapRule = "first"
	}
	if p.MinBaseQuality > 0 {
		p.BaseQualUnknown = "noseq"
	}
	return p, no
}

// noQualRule reads what happens to reads without base qualities.
func noQualRule(v, field string) (drop, noSeq bool, err error) {
	switch strings.ToLower(v) {
	case "", "keep":
	case "drop":
		drop = true
	case "noseq":
		noSeq = true
	default:
		err = fmt.Errorf("%s 只能是 keep、drop 或 noseq", field)
	}
	return
}

// PolicyOf writes a filter out as a policy.
func PolicyOf(f Filter, name string) Policy {
	rule := ""
	if f.NoOverlap && f.OverlapFirst {
		rule = "first"
	}
	noQual := keepDrop(f.NoQualDrop)
	if f.NoSeqDrop && !f.NoQualDrop {
		noQual = "noseq"
	}
	return Policy{Format: policyFormat, Name: name, ExcludeFlags: int(f.Excl), RequireFlags: int(f.Incl), MinMapQ: f.MinMapQ,
		MapQ255: keepDrop(f.MapQ255Drop), Unique: f.Unique, Primary: f.Primary, MinIdentity: f.MinIdent,
		IdentityUnknown: keepDrop(f.NoIdentDrop), MinAlignedLength: f.MinLen, CountDeletions: f.CountDel,
		MateOverlapOnce: f.NoOverlap, MinBaseQuality: f.MinBaseQ, BaseQualUnknown: noQual, MateOverlapRule: rule}
}

// Filter validates a policy and converts it to the engine's filter.
func (p Policy) Filter() (Filter, error) {
	if !knownPolicyFormat(p.Format) {
		return Filter{}, fmt.Errorf("不支持的规则格式 %q（应为 %s）", p.Format, policyFormat)
	}
	if p.ExcludeFlags < 0 || p.ExcludeFlags > 0xffff || p.RequireFlags < 0 || p.RequireFlags > 0xffff {
		return Filter{}, errors.New("FLAG 掩码应为 0–65535")
	}
	if p.MinMapQ < 0 || p.MinMapQ > 255 {
		return Filter{}, errors.New("min_mapq 应为 0–255")
	}
	if p.MinAlignedLength < 0 {
		return Filter{}, errors.New("min_aligned_length 不能为负数")
	}
	if p.MinBaseQuality < 0 || p.MinBaseQuality > 93 {
		return Filter{}, errors.New("min_base_quality 应为 0–93")
	}
	id := p.MinIdentity
	if id < 0 || id > 100 || math.IsNaN(id) {
		return Filter{}, errors.New("min_identity 应为 0–1（或 0–100%）")
	}
	drop := func(v, field string) (bool, error) {
		switch strings.ToLower(v) {
		case "", "keep":
			return false, nil
		case "drop":
			return true, nil
		}
		return false, fmt.Errorf("%s 只能是 keep 或 drop", field)
	}
	d255, err := drop(p.MapQ255, "mapq255")
	if err != nil {
		return Filter{}, err
	}
	dID, err := drop(p.IdentityUnknown, "identity_unknown")
	if err != nil {
		return Filter{}, err
	}
	dQ, dSeq, err := noQualRule(p.BaseQualUnknown, "base_quality_unknown")
	if err != nil {
		return Filter{}, err
	}
	switch p.MateOverlapRule {
	case "", "first":
		if p.MateOverlapRule != "" && !p.MateOverlapOnce {
			return Filter{}, errors.New("mate_overlap_rule 只能与 mate_overlap_once 一起用")
		}
	default:
		return Filter{}, errors.New("mate_overlap_rule 只能是 first，或者不写")
	}
	f := Filter{MinMapQ: p.MinMapQ, Excl: uint16(p.ExcludeFlags), Incl: uint16(p.RequireFlags), CountDel: p.CountDeletions,
		OverlapFirst: p.MateOverlapRule == "first",
		NoOverlap:    p.MateOverlapOnce, Unique: p.Unique, Primary: p.Primary, MinIdent: id, MinLen: p.MinAlignedLength,
		MapQ255Drop: d255, NoIdentDrop: dID, MinBaseQ: p.MinBaseQuality, NoQualDrop: dQ, NoSeqDrop: dSeq}
	f.normalize()
	return f, nil
}

// sensitivityInfo tells how rule B of a sensitivity comparison was made.
type sensitivityInfo struct {
	Rule       string   `json:"rule"`
	MinMapQ    int      `json:"effective_min_mapq"`        // MAPQ threshold in effect (unique implies 1)
	Dropped    []string `json:"dropped"`                   // fields B sets to "drop" and A keeps
	AlreadyOff []string `json:"already_dropped,omitempty"` // fields A drops itself
}

// sensitivityPolicy derives rule B of a sensitivity comparison from rule A:
// the same rule, with the reads whose attribute cannot be determined dropped
// for every threshold in effect. Thresholds are taken from the effective
// filter, not from the fields as written: unique implies MAPQ >= 1, so
// MAPQ 255 is undeterminable there too. The command line, the viewer and the
// manifest all go through this function.
func sensitivityPolicy(pa Policy) (Policy, sensitivityInfo, error) {
	info := sensitivityInfo{Rule: "B = A，但去除不可判断的 reads", Dropped: []string{}}
	f, err := pa.Filter()
	if err != nil {
		return Policy{}, info, err
	}
	_, _, info.MinMapQ = f.flagsAndMapQ()
	g := f
	put := func(on bool, was bool, field string, set *bool) {
		if !on {
			return
		}
		if was {
			info.AlreadyOff = append(info.AlreadyOff, field)
		} else {
			info.Dropped = append(info.Dropped, field)
		}
		*set = true
	}
	put(info.MinMapQ > 0, f.MapQ255Drop, "mapq255", &g.MapQ255Drop)
	put(f.MinIdent > 0, f.NoIdentDrop, "identity_unknown", &g.NoIdentDrop)
	put(f.MinBaseQ > 0, f.NoQualDrop, "base_quality_unknown", &g.NoQualDrop)
	if len(info.Dropped)+len(info.AlreadyOff) == 0 {
		return Policy{}, info, errors.New("规则 A 没有会产生不可判断 reads 的条件（MAPQ 门槛或唯一比对、一致度、碱基质量门槛）")
	}
	return PolicyOf(g, "B（A 去除不可判断）"), info, nil
}

// ParsePolicy reads a policy from a JSON file, or from an inline list such
// as "default", "q=30,P" or "mapq=20,x=0x904,minid=0.95" (command-line
// option names or JSON field names; a bare name sets a switch).
func ParsePolicy(arg, name string) (Policy, error) {
	arg = strings.TrimSpace(arg)
	if st, err := os.Stat(arg); err == nil && !st.IsDir() {
		data, err := os.ReadFile(arg)
		if err != nil {
			return Policy{}, err
		}
		p := PolicyOf(DefaultFilter(), name)
		dec := json.NewDecoder(bytes.NewReader(data))
		dec.DisallowUnknownFields()
		if err := dec.Decode(&p); err != nil {
			return Policy{}, fmt.Errorf("%s: %w", arg, err)
		}
		if p.Name == "" {
			p.Name = name
		}
		_, err = p.Filter()
		return p, err
	}
	p := PolicyOf(DefaultFilter(), name)
	if arg == "" || strings.EqualFold(arg, "default") {
		return p, nil
	}
	for _, kv := range strings.Split(arg, ",") {
		kv = strings.TrimSpace(kv)
		if kv == "" || strings.EqualFold(kv, "default") {
			continue
		}
		k, v, has := strings.Cut(kv, "=")
		k = strings.TrimLeft(strings.TrimSpace(k), "-")
		v = strings.TrimSpace(v)
		num := func() (int, error) {
			n, err := strconv.ParseInt(v, 0, 64)
			if err != nil {
				return 0, fmt.Errorf("规则 %q: %q 不是整数", k, v)
			}
			return int(n), nil
		}
		boolv := func() (bool, error) {
			if !has {
				return true, nil
			}
			return strconv.ParseBool(v)
		}
		var err error
		switch k {
		case "q", "mapq", "min_mapq":
			p.MinMapQ, err = num()
		case "x", "excl", "exclude_flags":
			p.ExcludeFlags, err = num()
		case "incl", "require_flags":
			p.RequireFlags, err = num()
		case "u", "unique":
			p.Unique, err = boolv()
		case "P", "primary":
			p.Primary, err = boolv()
		case "J", "count_deletions":
			p.CountDeletions, err = boolv()
		case "s", "mate_overlap_once":
			if p.MateOverlapRule = ""; v == "first" {
				p.MateOverlapOnce, p.MateOverlapRule = true, v
			} else {
				p.MateOverlapOnce, err = boolv()
			}
		case "mate_overlap_rule":
			p.MateOverlapRule = v
		case "minid", "min_identity":
			p.MinIdentity, err = strconv.ParseFloat(v, 64)
		case "minlen", "min_aligned_length":
			p.MinAlignedLength, err = num()
		case "mapq255":
			p.MapQ255 = v
		case "noid", "identity_unknown":
			p.IdentityUnknown = v
		case "bq", "min_base_quality":
			p.MinBaseQuality, err = num()
		case "noqual", "base_quality_unknown":
			p.BaseQualUnknown = v
		case "name":
			p.Name = v
		default:
			return Policy{}, fmt.Errorf("未知的规则项 %q", k)
		}
		if err != nil {
			return Policy{}, fmt.Errorf("规则 %q: %v", kv, err)
		}
	}
	_, err := p.Filter()
	return p, err
}

// String is a short human-readable summary, e.g. "MAPQ≥30 主比对 一致度≥0.95".
func (p Policy) String() string {
	var parts []string
	if p.ExcludeFlags != 1796 {
		parts = append(parts, fmt.Sprintf("排除FLAG %d", p.ExcludeFlags))
	}
	if p.RequireFlags != 0 {
		parts = append(parts, fmt.Sprintf("需含FLAG %d", p.RequireFlags))
	}
	if p.MinMapQ > 0 {
		parts = append(parts, fmt.Sprintf("MAPQ≥%d", p.MinMapQ))
	}
	if p.MapQ255 == "drop" {
		parts = append(parts, "去除MAPQ=255")
	}
	if p.Unique {
		parts = append(parts, "唯一比对")
	}
	if p.Primary {
		parts = append(parts, "主比对")
	}
	if p.MinIdentity > 0 {
		parts = append(parts, fmt.Sprintf("一致度≥%g", p.MinIdentity))
	}
	if p.IdentityUnknown == "drop" {
		parts = append(parts, "去除一致度未知")
	}
	if p.MinAlignedLength > 0 {
		parts = append(parts, fmt.Sprintf("比对长度≥%d", p.MinAlignedLength))
	}
	if p.CountDeletions {
		parts = append(parts, "计入缺失")
	}
	if p.MateOverlapOnce && p.MateOverlapRule == "first" {
		parts = append(parts, "配对重叠只计先到的一端")
	} else if p.MateOverlapOnce {
		parts = append(parts, "配对重叠计一次")
	}
	if p.MinBaseQuality > 0 {
		parts = append(parts, fmt.Sprintf("碱基质量≥%d", p.MinBaseQuality))
	}
	switch p.BaseQualUnknown {
	case "drop":
		parts = append(parts, "去除无碱基质量")
	case "noseq":
		parts = append(parts, "去除无序列")
	}
	if len(parts) == 0 {
		return "默认规则"
	}
	return strings.Join(parts, " ")
}
