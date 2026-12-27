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
	policyFormat = "deptrace-policy/1"
	// countingContract names the counting semantics (README, "计数规则").
	// It changes whenever a default or a definition changes.
	countingContract = "deptrace-counting/3"
)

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
	BaseQualUnknown  string  `json:"base_quality_unknown"` // keep | drop: reads without qualities (QUAL "*") while min_base_quality > 0
}

func keepDrop(drop bool) string {
	if drop {
		return "drop"
	}
	return "keep"
}

// PolicyOf writes a filter out as a policy.
func PolicyOf(f Filter, name string) Policy {
	return Policy{Format: policyFormat, Name: name, ExcludeFlags: int(f.Excl), RequireFlags: int(f.Incl), MinMapQ: f.MinMapQ,
		MapQ255: keepDrop(f.MapQ255Drop), Unique: f.Unique, Primary: f.Primary, MinIdentity: f.MinIdent,
		IdentityUnknown: keepDrop(f.NoIdentDrop), MinAlignedLength: f.MinLen, CountDeletions: f.CountDel,
		MateOverlapOnce: f.NoOverlap, MinBaseQuality: f.MinBaseQ, BaseQualUnknown: keepDrop(f.NoQualDrop)}
}

// Filter validates a policy and converts it to the engine's filter.
func (p Policy) Filter() (Filter, error) {
	if p.Format != "" && p.Format != policyFormat && p.Format != "bamdepth-policy/1" {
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
	dQ, err := drop(p.BaseQualUnknown, "base_quality_unknown")
	if err != nil {
		return Filter{}, err
	}
	f := Filter{MinMapQ: p.MinMapQ, Excl: uint16(p.ExcludeFlags), Incl: uint16(p.RequireFlags), CountDel: p.CountDeletions,
		NoOverlap: p.MateOverlapOnce, Unique: p.Unique, Primary: p.Primary, MinIdent: id, MinLen: p.MinAlignedLength,
		MapQ255Drop: d255, NoIdentDrop: dID, MinBaseQ: p.MinBaseQuality, NoQualDrop: dQ}
	f.normalize()
	return f, nil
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
			p.MateOverlapOnce, err = boolv()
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
	if p.MateOverlapOnce {
		parts = append(parts, "配对重叠计一次")
	}
	if p.MinBaseQuality > 0 {
		parts = append(parts, fmt.Sprintf("碱基质量≥%d", p.MinBaseQuality))
	}
	if p.BaseQualUnknown == "drop" {
		parts = append(parts, "去除无碱基质量")
	}
	if len(parts) == 0 {
		return "默认规则"
	}
	return strings.Join(parts, " ")
}
