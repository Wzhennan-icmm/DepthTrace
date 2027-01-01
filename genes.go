package main

// Choosing regions by gene: -G on the command line.

import (
	"errors"
	"fmt"
	"os"
	"strings"
)

// findGenes resolves a comma-separated list of gene names, gene IDs or
// transcript IDs (or @file, one per line) against the annotation. A name
// that is not in the annotation is an error, not a silent omission.
func findGenes(an *Annotation, spec string) ([]int, error) {
	var list []string
	if strings.HasPrefix(spec, "@") {
		data, err := os.ReadFile(spec[1:])
		if err != nil {
			return nil, err
		}
		for _, l := range strings.Split(string(data), "\n") {
			if f := strings.Fields(l); len(f) > 0 && f[0][0] != '#' {
				list = append(list, f[0])
			}
		}
	} else {
		list = strings.Split(spec, ",")
	}
	var out []int
	var missing []string
	seen := map[int]bool{}
	for _, q := range list {
		q = strings.TrimSpace(q)
		if q == "" {
			continue
		}
		hits := an.names[strings.ToLower(q)]
		if len(hits) == 0 {
			missing = append(missing, q)
		}
		for _, g := range hits {
			if !seen[g] {
				seen[g] = true
				out = append(out, g)
			}
		}
	}
	if len(missing) > 0 {
		return nil, fmt.Errorf("注释中没有基因 %s", strings.Join(missing, "、"))
	}
	if len(out) == 0 {
		return nil, errors.New("没有给出基因名")
	}
	return out, nil
}

// geneRegions lists the regions of genes on the BAM's references: the whole
// gene, or its exons or coding parts merged over all transcripts.
func geneRegions(bf *BamFile, an *Annotation, spec, feature string) ([]Region, error) {
	if an == nil {
		return nil, errors.New("-G 需要用 -g 指定注释文件")
	}
	genes, err := findGenes(an, spec)
	if err != nil {
		return nil, err
	}
	var out []Region
	for _, gi := range genes {
		g := &an.Genes[gi]
		tid, ok := bf.RefID(g.Chrom)
		if !ok {
			return nil, fmt.Errorf("基因 %s 所在的 %s 不在 BAM 中", g.Name, g.Chrom)
		}
		var ivs []iv
		switch strings.ToLower(feature) {
		case "", "gene":
			ivs = []iv{{g.Start, g.End}}
		case "exon":
			if ivs = g.Exons; len(ivs) == 0 {
				ivs = g.CDS
			}
		case "cds":
			ivs = g.CDS
		default:
			return nil, errors.New("-f 只能是 gene、exon 或 CDS")
		}
		if len(ivs) == 0 {
			return nil, fmt.Errorf("注释中基因 %s 没有 %s", g.Name, feature)
		}
		for k, x := range ivs {
			s, e := max(x.S, 0), min(x.E, bf.Refs[tid].Len)
			if s >= e {
				continue
			}
			name := g.Name
			if f := strings.ToLower(feature); f == "exon" || f == "cds" {
				name = fmt.Sprintf("%s:%s%d", g.Name, map[string]string{"exon": "exon", "cds": "CDS"}[f], k+1)
			}
			out = append(out, Region{Tid: tid, Start: s, End: e, Name: name})
		}
	}
	return out, nil
}

// geneNames lists the genes overlapping [s, e), by exon (or whole span for
// genes without exons) when any exon is hit, else marked as intronic.
func geneNames(an *Annotation, chrom string, s, e int64) string {
	if an == nil {
		return ""
	}
	var out []string
	for _, gi := range an.GenesIn(chrom, s, e) {
		g := &an.Genes[gi]
		n := g.Name
		if n == "" {
			n = g.ID
		}
		if hit := func(v []iv) bool {
			for _, x := range v {
				if x.S < e && x.E > s {
					return true
				}
			}
			return false
		}; len(g.Exons)+len(g.CDS) > 0 && !hit(g.Exons) && !hit(g.CDS) {
			n += "(intron)"
		}
		if !contains(out, n) {
			out = append(out, n)
		}
	}
	if len(out) == 0 {
		return "-"
	}
	return tsvSafe(strings.Join(out, ","))
}

// intersect returns the parts of the regions inside other, keeping the
// names of the regions (or, for unnamed ones, of the other).
func intersectRegions(a, b []Region) []Region {
	var out []Region
	for _, x := range a {
		for _, y := range b {
			if x.Tid != y.Tid {
				continue
			}
			if s, e := max(x.Start, y.Start), min(x.End, y.End); s < e {
				n := x.Name
				if n == "" {
					n = y.Name
				}
				out = append(out, Region{Tid: x.Tid, Start: s, End: e, Name: n})
			}
		}
	}
	return out
}
