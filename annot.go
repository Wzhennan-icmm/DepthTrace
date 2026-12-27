package main

// Gene annotation (GFF3 / GTF / BED) for the GUI gene track, gene-name
// search and per-gene / per-transcript depth statistics (PanDepth -g).

import (
	"bufio"
	"compress/gzip"
	"context"
	"errors"
	"fmt"
	"io"
	"net/url"
	"os"
	"sort"
	"strconv"
	"strings"
	"sync/atomic"
)

type iv struct{ S, E int64 } // 0-based, half-open

type Transcript struct {
	ID    string
	Gene  int
	Start int64
	End   int64
	Exons []iv
	CDS   []iv
}

type Gene struct {
	ID     string
	Name   string
	Type   string
	Chrom  string
	Start  int64
	End    int64
	Strand byte
	Exons  []iv // union over transcripts
	CDS    []iv // union over transcripts
	Tx     []int
}

type Annotation struct {
	Path    string
	Format  string
	Genes   []Gene
	Tx      []Transcript
	byChrom map[string][]int // gene indices sorted by start
	maxLen  map[string]int64
	names   map[string][]int // lower-case name / gene ID / transcript ID -> genes
	Lines   int
}

func mergeIvs(v []iv) []iv {
	if len(v) < 2 {
		return v
	}
	sort.Slice(v, func(i, j int) bool { return v[i].S < v[j].S })
	out := v[:1]
	for _, x := range v[1:] {
		if k := len(out) - 1; x.S <= out[k].E {
			out[k].E = max(out[k].E, x.E)
		} else {
			out = append(out, x)
		}
	}
	return out
}

func ivLen(v []iv) int64 {
	var n int64
	for _, x := range v {
		n += x.E - x.S
	}
	return n
}

type countReader struct {
	r io.Reader
	n *atomic.Int64
}

func (c countReader) Read(p []byte) (int, error) {
	k, err := c.r.Read(p)
	c.n.Add(int64(k))
	return k, err
}

// LoadAnnotation reads GFF3, GTF or BED (BED12 blocks become exons, thick
// part becomes CDS). Files may be gzip/bgzip compressed.
func LoadAnnotation(path string, prog *Progress) (*Annotation, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	st, _ := f.Stat()
	if prog != nil {
		prog.setTotal(st.Size())
	}
	var done atomic.Int64
	var r io.Reader = countReader{f, &done}
	br := bufio.NewReaderSize(r, 1<<20)
	if head, _ := br.Peek(2); len(head) == 2 && head[0] == 0x1f && head[1] == 0x8b {
		zr, err := gzip.NewReader(br)
		if err != nil {
			return nil, err
		}
		br = bufio.NewReaderSize(zr, 1<<20)
	}
	lower := strings.ToLower(strings.TrimSuffix(strings.TrimSuffix(path, ".gz"), ".bgz"))
	format := ""
	switch {
	case strings.HasSuffix(lower, ".gtf"):
		format = "GTF"
	case strings.HasSuffix(lower, ".gff"), strings.HasSuffix(lower, ".gff3"):
		format = "GFF3"
	case strings.HasSuffix(lower, ".bed"):
		format = "BED"
	}
	p := &annotParser{a: &Annotation{Path: path}, genes: map[string]int{}, txs: map[string]int{}}
	sc := bufio.NewScanner(br)
	sc.Buffer(make([]byte, 1<<20), 64<<20)
	for sc.Scan() {
		line := sc.Text()
		p.a.Lines++
		if prog != nil && p.a.Lines&0xffff == 0 {
			prog.done.Store(done.Load())
		}
		if line == "" || line[0] == '#' || strings.HasPrefix(line, "track") || strings.HasPrefix(line, "browser") {
			if strings.HasPrefix(line, "##FASTA") {
				break
			}
			continue
		}
		c := strings.Split(line, "\t")
		if format == "" {
			format = sniffFormat(c)
			if format == "" {
				return nil, fmt.Errorf("无法识别注释格式（第 %d 行），支持 GFF3 / GTF / BED", p.a.Lines)
			}
		}
		var err error
		switch format {
		case "GFF3", "GTF":
			if len(c) < 9 {
				continue
			}
			err = p.gffLine(c, format == "GTF")
		case "BED":
			if len(c) < 3 {
				c = strings.Fields(line)
				if len(c) < 3 {
					continue
				}
			}
			err = p.bedLine(c)
		}
		if err != nil {
			return nil, fmt.Errorf("第 %d 行: %v", p.a.Lines, err)
		}
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}
	p.a.Format = format
	p.finish()
	if len(p.a.Genes) == 0 {
		return nil, errors.New("注释文件中没有找到基因 / 转录本 / 区域")
	}
	if prog != nil {
		prog.done.Store(st.Size())
	}
	return p.a, nil
}

func sniffFormat(c []string) string {
	if len(c) >= 9 {
		if _, err := strconv.Atoi(c[3]); err == nil {
			if strings.Contains(c[8], "gene_id \"") || strings.Contains(c[8], "transcript_id \"") {
				return "GTF"
			}
			return "GFF3"
		}
	}
	if len(c) < 3 {
		c = strings.Fields(strings.Join(c, " "))
	}
	if len(c) >= 3 {
		_, e1 := strconv.ParseInt(c[1], 10, 64)
		_, e2 := strconv.ParseInt(c[2], 10, 64)
		if e1 == nil && e2 == nil {
			return "BED"
		}
	}
	return ""
}

type annotParser struct {
	a     *Annotation
	genes map[string]int // gene ID -> index
	txs   map[string]int // transcript ID -> index
	// GFF3: parent links of transcript-level features seen before their children
	txParent map[string]string
	txSpan   map[string]iv
	pending  []pendFeat // exon/CDS whose parent was not known yet
}

type pendFeat struct {
	parent string
	chrom  string
	v      iv
	cds    bool
	strand byte
}

func gffAttrs(s string, gtf bool) map[string]string {
	m := make(map[string]string, 8)
	if gtf {
		for _, part := range strings.Split(s, ";") {
			part = strings.TrimSpace(part)
			if part == "" {
				continue
			}
			k, v, ok := strings.Cut(part, " ")
			if !ok {
				continue
			}
			v = strings.Trim(strings.TrimSpace(v), `"`)
			if _, dup := m[k]; !dup {
				m[k] = v
			}
		}
		return m
	}
	for _, part := range strings.Split(s, ";") {
		k, v, ok := strings.Cut(strings.TrimSpace(part), "=")
		if !ok {
			continue
		}
		if strings.Contains(v, "%") {
			if u, err := url.PathUnescape(v); err == nil {
				v = u
			}
		}
		m[k] = v
	}
	return m
}

func firstAttr(m map[string]string, keys ...string) string {
	for _, k := range keys {
		if v := m[k]; v != "" {
			return v
		}
	}
	return ""
}

func (p *annotParser) gene(id, chrom string, strand byte) int {
	if g, ok := p.genes[id]; ok {
		return g
	}
	p.a.Genes = append(p.a.Genes, Gene{ID: strings.Clone(id), Chrom: strings.Clone(chrom), Start: -1, Strand: strand})
	p.genes[id] = len(p.a.Genes) - 1
	return len(p.a.Genes) - 1
}

func (p *annotParser) tx(id string, gene int) int {
	if t, ok := p.txs[id]; ok {
		return t
	}
	p.a.Tx = append(p.a.Tx, Transcript{ID: strings.Clone(id), Gene: gene, Start: -1})
	p.txs[id] = len(p.a.Tx) - 1
	g := &p.a.Genes[gene]
	g.Tx = append(g.Tx, len(p.a.Tx)-1)
	return len(p.a.Tx) - 1
}

func growSpan(s, e *int64, a, b int64) {
	if *s < 0 || a < *s {
		*s = a
	}
	if b > *e {
		*e = b
	}
}

var geneTypes = map[string]bool{"gene": true, "pseudogene": true, "ncRNA_gene": true, "transposable_element_gene": true,
	"protein_coding_gene": true, "rRNA_gene": true, "tRNA_gene": true, "snRNA_gene": true, "miRNA_gene": true}

func (p *annotParser) gffLine(c []string, gtf bool) error {
	s, err1 := strconv.ParseInt(c[3], 10, 64)
	e, err2 := strconv.ParseInt(c[4], 10, 64)
	if err1 != nil || err2 != nil {
		return errors.New("坐标不是整数")
	}
	v := iv{s - 1, e}
	chrom, typ := c[0], c[2]
	strand := byte('.')
	if len(c[6]) > 0 {
		strand = c[6][0]
	}
	at := gffAttrs(c[8], gtf)
	if gtf {
		gid := at["gene_id"]
		if gid == "" {
			return nil
		}
		g := p.gene(gid, chrom, strand)
		gg := &p.a.Genes[g]
		if gg.Name == "" {
			gg.Name = strings.Clone(firstAttr(at, "gene_name", "gene", "Name"))
		}
		if gg.Type == "" {
			gg.Type = strings.Clone(firstAttr(at, "gene_type", "gene_biotype", "biotype"))
		}
		growSpan(&gg.Start, &gg.End, v.S, v.E)
		tid := at["transcript_id"]
		if tid == "" || typ == "gene" {
			return nil
		}
		t := &p.a.Tx[p.tx(tid, g)]
		growSpan(&t.Start, &t.End, v.S, v.E)
		switch typ {
		case "exon":
			t.Exons = append(t.Exons, v)
		case "CDS":
			t.CDS = append(t.CDS, v)
		}
		return nil
	}
	// GFF3
	id := at["ID"]
	parents := at["Parent"]
	switch {
	case typ == "exon" || typ == "CDS":
		if parents == "" {
			if id == "" {
				return nil
			}
			parents = id // a bare exon/CDS line: treat as its own transcript
		}
		for _, par := range strings.Split(parents, ",") {
			p.pending = append(p.pending, pendFeat{parent: strings.Clone(par), chrom: strings.Clone(chrom), v: v, cds: typ == "CDS", strand: strand})
		}
	case geneTypes[typ] || (parents == "" && id != "" && !strings.HasSuffix(typ, "UTR") && typ != "region" && typ != "chromosome" && typ != "contig" && typ != "supercontig" && typ != "scaffold"):
		if id == "" {
			return nil
		}
		g := p.gene(id, chrom, strand)
		gg := &p.a.Genes[g]
		gg.Name = strings.Clone(firstAttr(at, "Name", "gene_name", "gene", "locus_tag"))
		gg.Type = strings.Clone(firstAttr(at, "biotype", "gene_biotype", "gene_type"))
		if gg.Type == "" {
			gg.Type = strings.Clone(typ)
		}
		growSpan(&gg.Start, &gg.End, v.S, v.E)
	case parents != "" && id != "":
		// transcript-level feature (mRNA, transcript, ncRNA, ...)
		if p.txParent == nil {
			p.txParent, p.txSpan = map[string]string{}, map[string]iv{}
		}
		par, _, _ := strings.Cut(parents, ",")
		p.txParent[strings.Clone(id)] = strings.Clone(par)
		p.txSpan[id] = v
		if nm := firstAttr(at, "gene_name", "gene"); nm != "" {
			if g, ok := p.genes[par]; ok && p.a.Genes[g].Name == "" {
				p.a.Genes[g].Name = strings.Clone(nm)
			}
		}
	}
	return nil
}

func (p *annotParser) bedLine(c []string) error {
	s, err1 := strconv.ParseInt(c[1], 10, 64)
	e, err2 := strconv.ParseInt(c[2], 10, 64)
	if err1 != nil || err2 != nil || e < s {
		return errors.New("BED 坐标错误")
	}
	name := fmt.Sprintf("%s:%d-%d", c[0], s+1, e)
	if len(c) >= 4 && c[3] != "" {
		name = c[3]
	}
	strand := byte('.')
	if len(c) >= 6 && len(c[5]) > 0 {
		strand = c[5][0]
	}
	id := name
	for k := 2; ; k++ { // BED names need not be unique
		if _, dup := p.genes[id]; !dup {
			break
		}
		id = fmt.Sprintf("%s_%d", name, k)
	}
	g := p.gene(id, c[0], strand)
	gg := &p.a.Genes[g]
	gg.Name, gg.Start, gg.End, gg.Type = strings.Clone(name), s, e, "region"
	t := &p.a.Tx[p.tx(id, g)]
	t.Start, t.End = s, e
	exons := []iv{{s, e}}
	if len(c) >= 12 {
		n, _ := strconv.Atoi(c[9])
		sizes := strings.Split(strings.TrimRight(c[10], ","), ",")
		starts := strings.Split(strings.TrimRight(c[11], ","), ",")
		if n > 0 && len(sizes) >= n && len(starts) >= n {
			exons = exons[:0]
			for k := 0; k < n; k++ {
				bs, _ := strconv.ParseInt(starts[k], 10, 64)
				bl, _ := strconv.ParseInt(sizes[k], 10, 64)
				exons = append(exons, iv{s + bs, s + bs + bl})
			}
		}
	}
	t.Exons = exons
	if len(c) >= 8 {
		ts, e1 := strconv.ParseInt(c[6], 10, 64)
		te, e2 := strconv.ParseInt(c[7], 10, 64)
		if e1 == nil && e2 == nil && te > ts {
			for _, x := range exons {
				if a, b := max(x.S, ts), min(x.E, te); a < b {
					t.CDS = append(t.CDS, iv{a, b})
				}
			}
		}
	}
	gg.Type = "region"
	return nil
}

// finish resolves GFF3 parent links and builds the indexes.
func (p *annotParser) finish() {
	a := p.a
	for _, pf := range p.pending {
		txID := pf.parent
		geneID := txID
		if par, ok := p.txParent[txID]; ok {
			geneID = par
			// walk up multi-level hierarchies (e.g. gene -> mRNA -> ...)
			for k := 0; k < 4; k++ {
				up, ok := p.txParent[geneID]
				if !ok {
					break
				}
				geneID = up
			}
		}
		g, ok := p.genes[geneID]
		if !ok {
			g = p.gene(geneID, pf.chrom, pf.strand)
			if sp, ok := p.txSpan[txID]; ok {
				growSpan(&a.Genes[g].Start, &a.Genes[g].End, sp.S, sp.E)
			}
		}
		t := &a.Tx[p.tx(txID, g)]
		if sp, ok := p.txSpan[txID]; ok {
			growSpan(&t.Start, &t.End, sp.S, sp.E)
		}
		growSpan(&t.Start, &t.End, pf.v.S, pf.v.E)
		if pf.cds {
			t.CDS = append(t.CDS, pf.v)
		} else {
			t.Exons = append(t.Exons, pf.v)
		}
	}
	p.pending = nil
	for i := range a.Tx {
		t := &a.Tx[i]
		t.Exons, t.CDS = mergeIvs(t.Exons), mergeIvs(t.CDS)
		g := &a.Genes[t.Gene]
		if t.Start >= 0 {
			growSpan(&g.Start, &g.End, t.Start, t.End)
		}
		g.Exons = append(g.Exons, t.Exons...)
		g.CDS = append(g.CDS, t.CDS...)
	}
	a.byChrom, a.maxLen, a.names = map[string][]int{}, map[string]int64{}, map[string][]int{}
	for i := range a.Genes {
		g := &a.Genes[i]
		g.Exons, g.CDS = mergeIvs(g.Exons), mergeIvs(g.CDS)
		if g.Start < 0 {
			continue
		}
		if g.Name == "" {
			g.Name = g.ID
		}
		a.byChrom[g.Chrom] = append(a.byChrom[g.Chrom], i)
		a.maxLen[g.Chrom] = max(a.maxLen[g.Chrom], g.End-g.Start)
		for _, k := range []string{g.Name, g.ID} {
			lk := strings.ToLower(k)
			if l := a.names[lk]; len(l) == 0 || l[len(l)-1] != i {
				a.names[lk] = append(a.names[lk], i)
			}
		}
		for _, ti := range g.Tx {
			lk := strings.ToLower(a.Tx[ti].ID)
			if l := a.names[lk]; len(l) == 0 || l[len(l)-1] != i {
				a.names[lk] = append(a.names[lk], i)
			}
		}
	}
	for _, idx := range a.byChrom {
		sort.Slice(idx, func(x, y int) bool { return a.Genes[idx[x]].Start < a.Genes[idx[y]].Start })
	}
}

// chromKey maps a BAM reference name onto the annotation's naming
// (chr1 <-> 1, chrM <-> MT, case-insensitive).
func (a *Annotation) chromKey(name string) (string, bool) {
	if _, ok := a.byChrom[name]; ok {
		return name, true
	}
	cands := []string{strings.TrimPrefix(name, "chr"), "chr" + name}
	switch strings.ToLower(name) {
	case "chrm", "m":
		cands = append(cands, "MT", "chrM", "M")
	case "mt":
		cands = append(cands, "chrM", "M")
	}
	for _, c := range cands {
		if _, ok := a.byChrom[c]; ok {
			return c, true
		}
	}
	for k := range a.byChrom {
		if strings.EqualFold(k, name) {
			return k, true
		}
	}
	return "", false
}

// GenesIn returns gene indices overlapping [s, e) on a BAM reference name.
func (a *Annotation) GenesIn(chrom string, s, e int64) []int {
	key, ok := a.chromKey(chrom)
	if !ok {
		return nil
	}
	idx := a.byChrom[key]
	lo := s - a.maxLen[key]
	j := sort.Search(len(idx), func(k int) bool { return a.Genes[idx[k]].Start >= lo })
	var out []int
	for ; j < len(idx) && a.Genes[idx[j]].Start < e; j++ {
		if a.Genes[idx[j]].End > s {
			out = append(out, idx[j])
		}
	}
	return out
}

// Search finds genes by name / gene ID / transcript ID: exact matches first,
// then prefix matches.
func (a *Annotation) Search(q string, limit int) []int {
	q = strings.ToLower(strings.TrimSpace(q))
	if q == "" {
		return nil
	}
	seen := map[int]bool{}
	var out []int
	for _, g := range a.names[q] {
		if !seen[g] {
			seen[g] = true
			out = append(out, g)
		}
	}
	if len(out) >= limit {
		return out[:limit]
	}
	var pref []string
	for k := range a.names {
		if strings.HasPrefix(k, q) && k != q {
			pref = append(pref, k)
		}
	}
	sort.Slice(pref, func(i, j int) bool {
		if len(pref[i]) != len(pref[j]) {
			return len(pref[i]) < len(pref[j])
		}
		return pref[i] < pref[j]
	})
	for _, k := range pref {
		for _, g := range a.names[k] {
			if !seen[g] {
				seen[g] = true
				out = append(out, g)
				if len(out) >= limit {
					return out
				}
			}
		}
	}
	return out
}

// StatRow is one output row of per-feature statistics.
type StatRow struct {
	Gene  int
	Tx    int // -1 for gene-level rows
	ID    string
	Name  string
	Chrom string
	Start int64
	End   int64
	Ivs   []iv
}

// StatRows lists the rows for depth statistics. feature is "CDS", "exon" or
// "gene" (whole span). Like PanDepth -g, the default level is the parent of
// the CDS/exon features (the transcript); geneLevel merges all transcripts.
// Genes without CDS are skipped in CDS mode; in exon mode a transcript
// without exon lines falls back to its CDS, then to its span.
func (a *Annotation) StatRows(genes []int, feature string, geneLevel bool) []StatRow {
	var rows []StatRow
	pick := func(ex, cds []iv, s, e int64) []iv {
		switch feature {
		case "CDS":
			return cds
		case "exon":
			if len(ex) > 0 {
				return ex
			}
			if len(cds) > 0 { // CDS-only annotations: coding parts are exonic
				return cds
			}
			return []iv{{s, e}} // bare gene / BED3 region
		default:
			return []iv{{s, e}}
		}
	}
	for _, gi := range genes {
		g := &a.Genes[gi]
		if geneLevel || feature == "gene" || len(g.Tx) == 0 {
			v := pick(g.Exons, g.CDS, g.Start, g.End)
			if len(v) == 0 {
				continue
			}
			rows = append(rows, StatRow{Gene: gi, Tx: -1, ID: g.ID, Name: g.Name, Chrom: g.Chrom, Start: v[0].S, End: v[len(v)-1].E, Ivs: v})
			continue
		}
		for _, ti := range g.Tx {
			t := &a.Tx[ti]
			v := pick(t.Exons, t.CDS, t.Start, t.End)
			if len(v) == 0 {
				continue
			}
			rows = append(rows, StatRow{Gene: gi, Tx: ti, ID: t.ID, Name: g.Name, Chrom: g.Chrom, Start: v[0].S, End: v[len(v)-1].E, Ivs: v})
		}
	}
	return rows
}

// FeatureStats computes per-row depth statistics for one BAM file, using
// the BED path of Export (only regions near features are decoded).
func FeatureStats(ctx context.Context, bf *BamFile, rows []StatRow, flt Filter, threads int, prog *Progress) ([]acc, error) {
	var bed []Region
	var group []int
	for ri, r := range rows {
		tid, ok := bf.RefID(r.Chrom)
		if !ok {
			continue
		}
		L := bf.Refs[tid].Len
		for _, x := range r.Ivs {
			s, e := max(x.S, 0), min(x.E, L)
			if s < e {
				bed = append(bed, Region{Tid: tid, Start: s, End: e})
				group = append(group, ri)
			}
		}
	}
	res := make([]acc, len(rows))
	if len(bed) == 0 {
		return res, nil
	}
	o := &ExportOpts{Files: []*BamFile{bf}, Bed: bed, Filter: flt, Threads: threads, Prog: prog}
	if err := Export(ctx, o); err != nil {
		return nil, err
	}
	for i, a := range o.BedAcc {
		res[group[i]].sum += a.sum
		res[group[i]].cov += a.cov
	}
	return res, nil
}
