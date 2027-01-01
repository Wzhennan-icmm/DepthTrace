package main

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
	"sync"
	"sync/atomic"
	"time"
)

type Region struct {
	Tid   int    `json:"tid"`
	Start int64  `json:"start"` // 0-based, inclusive
	End   int64  `json:"end"`   // exclusive
	Name  string `json:"name,omitempty"`
}

// parsePos parses "1,234,567", "1.5M", "200k", "2e6".
func parsePos(s string) (int64, error) {
	s = strings.ReplaceAll(strings.TrimSpace(s), ",", "")
	s = strings.ReplaceAll(s, "_", "")
	mult := 1.0
	if n := len(s); n > 0 {
		switch s[n-1] {
		case 'k', 'K':
			mult, s = 1e3, s[:n-1]
		case 'm', 'M':
			mult, s = 1e6, s[:n-1]
		case 'g', 'G':
			mult, s = 1e9, s[:n-1]
		case 'b', 'B':
			s = s[:n-1]
		}
	}
	if s == "" {
		return 0, errors.New("空坐标")
	}
	if v, err := strconv.ParseInt(s, 10, 64); err == nil && mult == 1 {
		return v, nil
	}
	f, err := strconv.ParseFloat(s, 64)
	if err != nil || math.IsNaN(f) || math.IsInf(f, 0) {
		return 0, fmt.Errorf("无法解析坐标 %q", s)
	}
	return int64(math.Round(f * mult)), nil
}

// ParseRegion parses samtools-style regions: "chr1", "chr1:1000",
// "chr1:1,000-2,000" (1-based inclusive). Returns a 0-based half-open region.
func (bf *BamFile) ParseRegion(s string) (Region, error) {
	s = strings.TrimSpace(s)
	name, rng := s, ""
	if i := strings.LastIndexByte(s, ':'); i > 0 {
		if _, ok := bf.refByName[s]; !ok { // names may contain ':' (e.g. HLA contigs)
			name, rng = s[:i], s[i+1:]
		}
	}
	tid, ok := bf.RefID(name)
	if !ok {
		return Region{}, fmt.Errorf("输入文件中没有参考序列 %q", name)
	}
	L := bf.Refs[tid].Len
	r := Region{Tid: tid, Start: 0, End: L}
	if rng != "" {
		a, b, dash := rng, "", false
		if j := strings.IndexByte(rng, '-'); j >= 0 {
			a, b, dash = rng[:j], rng[j+1:], true
		}
		v, err := parsePos(a)
		if err != nil {
			return r, err
		}
		r.Start = max(v-1, 0)
		if dash && strings.TrimSpace(b) != "" {
			e, err := parsePos(b)
			if err != nil {
				return r, err
			}
			r.End = e
		}
	}
	r.End = min(r.End, L)
	if r.Start >= r.End {
		return r, fmt.Errorf("区域 %q 为空或超出染色体长度 (%d)", s, L)
	}
	return r, nil
}

// ReadBed reads chrom/start/end[/name] lines (0-based, half-open).
func ReadBed(bf *BamFile, path string) ([]Region, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []Region
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1<<20), 1<<20)
	ln, skipped := 0, 0
	for sc.Scan() {
		ln++
		line := strings.TrimRight(sc.Text(), "\r")
		if line == "" || line[0] == '#' || strings.HasPrefix(line, "track") || strings.HasPrefix(line, "browser") {
			continue
		}
		c := bedFields(line)
		if len(c) < 3 {
			return nil, fmt.Errorf("BED 第 %d 行列数不足", ln)
		}
		tid, ok := bf.RefID(c[0])
		if !ok {
			skipped++
			continue
		}
		s, err1 := strconv.ParseInt(c[1], 10, 64)
		e, err2 := strconv.ParseInt(c[2], 10, 64)
		if err1 != nil || err2 != nil {
			return nil, fmt.Errorf("BED 第 %d 行坐标错误", ln)
		}
		s, e = max(s, 0), min(e, bf.Refs[tid].Len)
		if s >= e {
			continue
		}
		r := Region{Tid: tid, Start: s, End: e}
		if len(c) >= 4 {
			r.Name = c[3]
		}
		out = append(out, r)
	}
	if skipped > 0 {
		fmt.Fprintf(os.Stderr, "提示: BED 中 %d 行的染色体不在输入文件的头部，已跳过\n", skipped)
	}
	return out, sc.Err()
}

// bedFields splits a BED line: at tabs when it has them, so that a name may
// contain spaces and an empty name stays empty, else at white space.
func bedFields(line string) []string {
	if c := strings.Split(line, "\t"); len(c) >= 3 {
		if _, err := strconv.ParseInt(strings.TrimSpace(c[1]), 10, 64); err == nil && !strings.ContainsAny(strings.TrimSpace(c[2]), " ") {
			for i := range c {
				c[i] = strings.TrimSpace(c[i])
			}
			return c
		}
	}
	return strings.Fields(line)
}

func mergeRegions(rs []Region) []Region { return mergeRegionsGap(rs, 0) }

// regionGap is the distance up to which it pays to read the gap between two
// regions of these files. An index leads to the first alignment overlapping a
// stretch of 16 kb, so everything one alignment length and up to 16 kb before
// a region is read anyway.
func regionGap(files ...*BamFile) int64 {
	span := 0
	for _, f := range files {
		span = max(span, f.SpanP99)
	}
	return 16<<10 + min(2*int64(span), 1<<20)
}

// mergeRegionsGap merges sorted regions that overlap or are closer than gap.
func mergeRegionsGap(rs []Region, gap int64) []Region {
	c := append([]Region(nil), rs...)
	sort.Slice(c, func(i, j int) bool {
		if c[i].Tid != c[j].Tid {
			return c[i].Tid < c[j].Tid
		}
		return c[i].Start < c[j].Start
	})
	var out []Region
	for _, r := range c {
		r.Name = ""
		if k := len(out) - 1; k >= 0 && out[k].Tid == r.Tid && r.Start <= out[k].End+gap {
			out[k].End = max(out[k].End, r.End)
		} else {
			out = append(out, r)
		}
	}
	return out
}

// ---------------------------------------------------------------------------

type ExportOpts struct {
	Files                           []*BamFile
	Labels                          []string
	Regions                         []Region        // coordinates of Files[0]; other files are matched by name
	Bin                             int64           // window size, 0 = no window output
	Step                            int64           // window step (bedtools makewindows -s); 0 = Bin
	WinFmt                          string          // pandepth | bedgraph | detail | matrix
	WinFunc                         func(*slideWin) // receives every window (per-file stats) instead of WinOut
	Site                            int             // 0 none, 1 covered sites, 2 all sites
	ChrStat                         bool
	Bed                             []Region
	GC                              *Fasta
	Filter                          Filter
	Threads                         int
	Prog                            *Progress
	WinOut, SiteOut, ChrOut, BedOut io.Writer
	Segs                            []*Segment    // optional, per file: also fill these bins/histograms (plot)
	Align                           int64         // tasks are multiples of this (bins of Segs never span tasks)
	BedAcc                          []acc         // filled after Export: per-region totals of Bed
	NoIdent                         atomic.Uint64 // reads without a known identity while MinIdent is set
	MapQ255                         atomic.Uint64 // reads with MAPQ 255 while a MAPQ threshold is set
	NoQual                          atomic.Uint64 // reads without base qualities while MinBaseQ is set
}

type xtask struct {
	tid    int
	ts, te int64
	reg    int
	tids   []int
	chunks [][]Chunk
	share  [][]cacheRange
	near   []int64
	cbytes int64
	proofs []*proof
}

type winRec struct {
	tid         int
	start, end  int64
	sum         uint64
	cov, mn, mx uint32
	gc, acgt    uint32
	sums        []uint64 // matrix: per file
}

// naSum marks a matrix value of a sample that lacks the reference.
const naSum = ^uint64(0)

type bedPart struct {
	idx int
	sum uint64
	cov uint32
}

// slideWin is a window [Idx*Step, Idx*Step+Bin) clipped to its region, or
// while tasks are merged, the part of it computed so far.
type slideWin struct {
	Tid, reg   int
	Idx        int64
	Start, End int64
	wend       int64 // end of the whole window
	F          []fwin
	GC, ACGT   uint32
}

type fwin struct {
	Sum         uint64
	Cov, Mn, Mx uint32
}

// maxStepRatio bounds Bin/Step: every base belongs to at most this many windows.
const maxStepRatio = 100000

type taskOut struct {
	cmp   *cmpOut
	t     *xtask
	wins  []winRec
	wtext []byte // the windows, formatted
	slide []slideWin
	site  []byte
	sum   uint64
	cov   uint64
	bed   []bedPart
	err   error
}

type acc struct {
	sum uint64
	cov uint64
}

// Export streams window/site/region statistics in genome order.
func Export(ctx context.Context, o *ExportOpts) error {
	if len(o.Files) == 0 {
		return errors.New("没有输入文件")
	}
	if o.Threads < 1 {
		o.Threads = 1
	}
	f0 := o.Files[0]
	nf := len(o.Files)
	for _, f := range o.Files {
		if f.index() == nil {
			return fmt.Errorf("%s: %w", f.Name, errNoIndex)
		}
	}
	regions := o.Regions
	if len(regions) == 0 {
		if len(o.Bed) > 0 && o.Bin == 0 && o.Site == 0 && !o.ChrStat {
			// decode only around the BED regions; nearby regions (e.g. the
			// exons of one gene) share a task so their BGZF blocks are read once
			regions = mergeRegionsGap(o.Bed, regionGap(o.Files...))
		} else {
			for t, r := range f0.Refs {
				if r.Len > 0 {
					regions = append(regions, Region{Tid: t, Start: 0, End: r.Len})
				}
			}
		}
	}
	// per-file tid mapping by reference name
	tidMap := make([][]int, nf)
	for k, f := range o.Files {
		tidMap[k] = make([]int, len(f0.Refs))
		for t, r := range f0.Refs {
			if k == 0 {
				tidMap[k][t] = t
			} else if id, ok := f.refByName[r.Name]; ok {
				tidMap[k][t] = id
			} else {
				tidMap[k][t] = -1
			}
		}
	}
	// the exact targets, for counting reads: tasks may cover the gaps between
	// nearby BED regions, and regions given with -R may overlap
	var exact map[int][]Region
	prior := make([][]Region, len(regions))
	if want := o.Regions; len(want) > 0 || len(o.Regions) == 0 && len(o.Bed) > 0 && o.Bin == 0 && o.Site == 0 && !o.ChrStat {
		if len(want) == 0 {
			want = o.Bed
		}
		exact = map[int][]Region{}
		for _, r := range mergeRegions(want) {
			exact[r.Tid] = append(exact[r.Tid], r)
		}
		byTid := map[int][]int{}
		for i, r := range regions {
			for _, k := range byTid[r.Tid] {
				if p := regions[k]; p.Start < r.End && p.End > r.Start {
					prior[i] = append(prior[i], p)
				}
			}
			if len(o.Regions) > 0 {
				byTid[r.Tid] = append(byTid[r.Tid], i)
			}
		}
	}
	// tasks
	var total int64
	for _, r := range regions {
		total += r.End - r.Start
	}
	lens := limitsFor(o.Files...)
	bin := o.Bin
	if bin <= 0 {
		bin = 1
	}
	sliding := o.Bin > 0 && (o.WinFunc != nil || o.Step > 0 && o.Step != o.Bin)
	step := o.Step
	if step <= 0 {
		step = o.Bin
	}
	if sliding && o.Bin/step > maxStepRatio {
		return fmt.Errorf("步长太小：窗口 %d bp、步长 %d bp，每个碱基会属于 %d 个窗口（最多 %d）", o.Bin, step, o.Bin/step, maxStepRatio)
	}
	T := taskSize(total, bin, o.Threads, lens)
	if sliding { // windows need not align with tasks; bound the windows per task
		T = taskSize(total, 1, o.Threads, lens)
		T = min(T, max(step<<18-o.Bin, step, 1<<16))
	}
	// Per-base text of one file goes out as BGZF blocks made by the workers,
	// if nobody needs to see the text.
	siteBGZF, _ := o.SiteOut.(*bgzfWriter)
	zip := o.Site > 0 && nf == 1 && siteBGZF != nil
	if o.Site > 0 {
		siteT := int64(256 << 10) // bounds the text in memory
		if zip {
			siteT = 1 << 20
		}
		T = min(T, max(siteT/bin, 1)*bin)
		if bin > maxAlignedBin {
			T = siteT
		}
	}
	if o.Bin > 0 && o.Bin < 16 && !sliding { // bounds the windows in memory
		T = min(T, 256<<10/o.Bin*o.Bin)
	}
	unit := int64(1) // tasks end at multiples of it
	if !sliding && bin <= maxAlignedBin {
		unit = bin
	}
	if a := o.Align; a > 1 {
		u := a
		if !sliding && o.Bin > 1 && o.Bin <= maxAlignedBin {
			u = lcm(o.Bin, a)
		}
		if u <= maxAlignedBin {
			T, unit = (T+u-1)/u*u, u
		} else {
			for _, sg := range o.Segs {
				if sg != nil {
					sg.spanning = true
				}
			}
		}
	}
	var tasks []*xtask
	cut := newCutter(T, unit, total, o.Threads, lens)
	for ri, r := range regions {
		first := len(tasks)
		for ts := r.Start; ts < r.End; {
			te := cut.next(ts, r.End)
			xt := &xtask{tid: r.Tid, ts: ts, te: te, reg: ri, tids: make([]int, nf), chunks: make([][]Chunk, nf), share: make([][]cacheRange, nf), near: make([]int64, nf), proofs: make([]*proof, nf)}
			for k, f := range o.Files {
				id := tidMap[k][r.Tid]
				xt.tids[k] = id
				if id >= 0 {
					xt.chunks[k] = f.index().Query(id, ts, te)
					xt.near[k] = f.index().nearEnd(id, te)
					xt.cbytes += chunkBytes(xt.chunks[k])
				}
			}
			xt.cbytes++
			tasks = append(tasks, xt)
			ts = te
		}
		for i := first + 1; i < len(tasks); i++ {
			for k := range o.Files {
				shareWith(&tasks[i-1].share[k], &tasks[i].share[k], tasks[i-1].chunks[k], tasks[i].chunks[k])
			}
		}
	}
	for k, f := range o.Files {
		var ps []*proof
		for _, t := range tasks {
			if t.tids[k] >= 0 {
				t.proofs[k] = &proof{tid: int32(t.tids[k]), ts: t.ts, te: t.te, chunks: t.chunks[k]}
				ps = append(ps, t.proofs[k])
			}
		}
		f.prove(ps)
	}
	if o.Prog != nil {
		var tb int64
		for _, t := range tasks {
			tb += t.cbytes
		}
		o.Prog.addTotal(tb)
	}
	// BED lookup per tid
	bedBy := map[int][]int{}
	bedMaxLen := map[int]int64{}
	for i, r := range o.Bed {
		bedBy[r.Tid] = append(bedBy[r.Tid], i)
		bedMaxLen[r.Tid] = max(bedMaxLen[r.Tid], r.End-r.Start)
	}
	for t := range bedBy {
		idx := bedBy[t]
		sort.Slice(idx, func(a, b int) bool { return o.Bed[idx[a]].Start < o.Bed[idx[b]].Start })
	}
	bedAcc := make([]acc, len(o.Bed))
	chrAcc := make([]acc, len(f0.Refs))

	bulk := false
	if cacheAll {
		var total int64
		for _, t := range tasks {
			total += t.cbytes
		}
		bulk = blkCache.tooBig(total)
	}
	// The workers format the windows, unless some have to be put together from
	// the parts in different tasks.
	fmtWins := o.WinOut != nil && o.Bin > 0 && !sliding
	for i, t := range tasks {
		if t.ts%bin != 0 && i > 0 && tasks[i-1].tid == t.tid && tasks[i-1].te == t.ts {
			fmtWins = false
		}
	}
	// a sample without this reference, or this part of it, has no value; zero
	// coverage inside a reference is 0
	setNA := func(wr *winRec) {
		for k := range wr.sums {
			id := tidMap[k][wr.tid]
			if id < 0 || wr.end > o.Files[k].Refs[id].Len {
				wr.sums[k] = naSum
			}
		}
	}
	// direct: only window statistics are needed, which come straight from the
	// difference array
	direct := nf == 1 && o.Bin > 0 && !sliding && o.Site == 0 && len(o.Bed) == 0 && len(o.Segs) == 0
	work := func(w *worker, t *xtask) *taskOut {
		out := &taskOut{t: t}
		n := int(t.te - t.ts)
		if len(w.depths) < nf {
			w.depths = make([][]int32, nf)
		}
		// zero: the indexes have no alignments here, so there are no depths
		// to look at (most of the genome in a targeted or small data set)
		zero := o.Site != 2 && len(o.Segs) == 0 && (!sliding || step == o.Bin || gcd(o.Bin, step) >= minCell)
		for k, f := range o.Files {
			if len(t.chunks[k]) > 0 {
				zero = false
			} else if err := w.none(t.proofs[k]); err != nil {
				out.err = fmt.Errorf("%s: %w", f.Name, err)
				return out
			}
		}
		for k, f := range o.Files {
			if zero {
				break
			}
			var d []int32
			if nf > 1 {
				if cap(w.depths[k]) < n+1 {
					w.depths[k] = make([]int32, n+1)
				}
				d = w.depths[k][:n+1]
			}
			if t.tids[k] < 0 || len(t.chunks[k]) == 0 {
				if nf == 1 {
					w.diff = grow(w.diff, n+1)
					d = w.diff[:n+1]
				}
				clear(d)
				w.depths[k] = d
				continue
			}
			w.attach(f)
			seg := &Segment{Tid: t.tids[k], Start: regions[t.reg].Start}
			tk := &task{seg: seg, ts: t.ts, te: t.te, chunks: t.chunks[k], share: t.share[k], near: t.near[k], bulk: bulk, exact: exact[t.tid], prior: prior[t.reg], proof: t.proofs[k]}
			if err := w.timeFill(tk, &o.Filter); err != nil {
				out.err = fmt.Errorf("%s: %w", f.Name, err)
				return out
			}
			if w.noIdent > 0 {
				o.NoIdent.Add(w.noIdent)
			}
			if w.mapq255 > 0 {
				o.MapQ255.Add(w.mapq255)
			}
			if w.noQual > 0 {
				o.NoQual.Add(w.noQual)
			}
			if direct {
				d = nil
			} else if nf == 1 { // in place
				d = w.diff[:n+1]
				cumsum(d[:n], w.diff[:n], 0)
			} else {
				cumsum(d[:n], w.diff[:n], 0)
			}
			if k < len(o.Segs) && o.Segs[k] != nil && t.ts < o.Segs[k].End {
				w.reduce(&task{seg: o.Segs[k], ts: t.ts, te: min(t.te, o.Segs[k].End)}, d)
			}
			w.depths[k] = d
		}
		var seq []byte
		if o.GC != nil && o.Bin > 0 {
			seq = o.GC.Fetch(f0.Refs[t.tid].Name, t.ts, t.te, w.seq)
			w.seq = seq
		}
		if fmtWins {
			out.wins = w.wins[:0]
		} else if o.Bin > 0 && !sliding && nf == 1 {
			out.wins = make([]winRec, 0, (t.te-1)/o.Bin-t.ts/o.Bin+1)
		}
		// windows
		if sliding && step == o.Bin {
			out.slide = w.inARow(t, regions[t.reg], o.Bin, seq, nf, zero)
		} else if g := gcd(o.Bin, max(step, 1)); sliding && g >= minCell {
			out.slide = w.slideCells(t, regions[t.reg], o.Bin, step, g, seq, nf, zero)
		} else if sliding {
			out.slide = w.slide(t, regions[t.reg], o.Bin, step, seq, nf, o.WinFmt == "detail" || o.WinFunc != nil)
		} else if o.Bin > 0 {
			B := o.Bin
			var run int32
			for x := t.ts; x < t.te; {
				be := min((x/B+1)*B, t.te)
				wr := winRec{tid: t.tid, start: x, end: be}
				if zero && nf > 1 {
					wr.sums = make([]uint64, nf)
				} else if nf == 1 {
					st := depthStat{zeros: uint32(be - x)}
					if zero {
					} else if direct && w.depths[0] == nil {
						st, run = diffStat(w.diff[x-t.ts:be-t.ts], run)
					} else {
						st = depStat(w.depths[0][x-t.ts : be-t.ts])
					}
					wr.sum, wr.cov, wr.mn, wr.mx = st.sum, uint32(be-x)-st.zeros, st.mn, st.mx
				} else {
					wr.sums = make([]uint64, nf)
					for k := 0; k < nf; k++ {
						st := depStat(w.depths[k][x-t.ts : be-t.ts])
						wr.sums[k] = st.sum
					}
				}
				if seq != nil {
					for _, c := range seq[x-t.ts : be-t.ts] {
						wr.gc += uint32(gcTable[c])
						wr.acgt += uint32(acgtTable[c])
					}
				}
				out.wins = append(out.wins, wr)
				x = be
			}
		}
		// sites; NA where a file lacks the chromosome (or this part of it)
		if o.Site > 0 && !zero {
			name := f0.Refs[t.tid].Name
			if zip {
				if w.zip == nil {
					w.zip = new(siteZip)
				}
				out.site = w.zip.add(nil, name, t.ts+1, w.depths[0][:n], o.Site == 2)
			} else if nf == 1 {
				out.site = appendSites(nil, name, t.ts+1, w.depths[0][:n], o.Site == 2)
			} else {
				out.site = w.siteMatrix(name, t, o, n, nf)
			}
		}
		// totals and BED parts (first file)
		if o.ChrStat {
			if nf == 1 && o.Bin > 0 && !sliding {
				for i := range out.wins {
					out.sum += out.wins[i].sum
					out.cov += uint64(out.wins[i].cov)
				}
			} else if !zero {
				st := depStat(w.depths[0][:n])
				out.sum, out.cov = st.sum, uint64(n)-uint64(st.zeros)
			}
		}
		if fmtWins {
			b := make([]byte, 0, len(out.wins)*(len(f0.Refs[t.tid].Name)+48+8*nf))
			for i := range out.wins {
				setNA(&out.wins[i])
				b = formatWin(b, f0.Refs[t.tid].Name, &out.wins[i], o, nf)
			}
			out.wtext = b
			w.wins, out.wins = out.wins, nil
		}
		if idx := bedBy[t.tid]; len(idx) > 0 {
			lo := t.ts - bedMaxLen[t.tid]
			j := sort.Search(len(idx), func(a int) bool { return o.Bed[idx[a]].Start >= lo })
			for ; j < len(idx) && o.Bed[idx[j]].Start < t.te; j++ {
				r := o.Bed[idx[j]]
				s, e := max(r.Start, t.ts), min(r.End, t.te)
				if s >= e || zero {
					continue
				}
				st := depStat(w.depths[0][s-t.ts : e-t.ts])
				out.bed = append(out.bed, bedPart{idx: idx[j], sum: st.sum, cov: uint32(e-s) - st.zeros})
			}
		}
		return out
	}

	// consumer: merge partial windows and write in order
	var wbuf *bufio.Writer
	if o.WinOut != nil && o.Bin > 0 {
		wbuf = bufio.NewWriterSize(o.WinOut, 1<<20)
		writeWinHeader(wbuf, o, nf)
	}
	var open *winRec
	var line []byte
	emit := func(wr *winRec) error {
		if wbuf == nil {
			return nil
		}
		setNA(wr)
		line = formatWin(line[:0], f0.Refs[wr.tid].Name, wr, o, nf)
		_, err := wbuf.Write(line)
		return err
	}
	// sliding windows: merge the parts computed by consecutive tasks, emit in order
	var pend []slideWin
	emitSlide := func(sw *slideWin) error {
		if o.WinFunc != nil {
			o.WinFunc(sw)
			return nil
		}
		wr := winRec{tid: sw.Tid, start: sw.Start, end: sw.End, gc: sw.GC, acgt: sw.ACGT}
		if nf == 1 {
			wr.sum, wr.cov, wr.mn, wr.mx = sw.F[0].Sum, sw.F[0].Cov, sw.F[0].Mn, sw.F[0].Mx
		} else {
			wr.sums = make([]uint64, nf)
			for k := range sw.F {
				wr.sums[k] = sw.F[k].Sum
			}
		}
		return emit(&wr)
	}
	consumeSlide := func(r *taskOut) error {
		j := 0
		for i := range r.slide {
			p := &r.slide[i]
			for j < len(pend) && pend[j].reg == p.reg && pend[j].Idx < p.Idx {
				j++
			}
			if j < len(pend) && pend[j].reg == p.reg && pend[j].Idx == p.Idx {
				q := &pend[j]
				q.End = p.End
				for k := range q.F {
					q.F[k].Sum += p.F[k].Sum
					q.F[k].Cov += p.F[k].Cov
					q.F[k].Mn = min(q.F[k].Mn, p.F[k].Mn)
					q.F[k].Mx = max(q.F[k].Mx, p.F[k].Mx)
				}
				q.GC += p.GC
				q.ACGT += p.ACGT
				continue
			}
			c := *p
			c.F = append([]fwin(nil), p.F...)
			pend = append(pend, c)
			j = len(pend)
		}
		n := 0
		for n < len(pend) && pend[n].End == pend[n].wend {
			if err := emitSlide(&pend[n]); err != nil {
				return err
			}
			n++
		}
		if n > 0 {
			pend = append(pend[:0], pend[n:]...)
		}
		return nil
	}
	last := make([]*proof, nf)
	consume := func(r *taskOut) error {
		for k, p := range r.t.proofs {
			if p == nil {
				continue
			}
			if err := p.settle(last[k]); err != nil {
				return fmt.Errorf("%s: %w", o.Files[k].Name, err)
			}
			last[k] = p
		}
		if sliding {
			if err := consumeSlide(r); err != nil {
				return err
			}
		}
		if len(r.wtext) > 0 {
			if _, err := wbuf.Write(r.wtext); err != nil {
				return err
			}
		}
		for i := range r.wins {
			wr := &r.wins[i]
			if open != nil && open.tid == wr.tid && open.end == wr.start && open.start/o.Bin == wr.start/o.Bin {
				open.end = wr.end
				open.sum += wr.sum
				open.cov += wr.cov
				open.mn = min(open.mn, wr.mn)
				open.mx = max(open.mx, wr.mx)
				open.gc += wr.gc
				open.acgt += wr.acgt
				for k := range wr.sums {
					open.sums[k] += wr.sums[k]
				}
				continue
			}
			if open != nil {
				if err := emit(open); err != nil {
					return err
				}
			}
			c := *wr
			open = &c
		}
		if zip {
			siteBGZF.writeBlocks(r.site)
		} else if r.site != nil && o.SiteOut != nil {
			if _, err := o.SiteOut.Write(r.site); err != nil {
				return err
			}
		}
		chrAcc[r.t.tid].sum += r.sum
		chrAcc[r.t.tid].cov += r.cov
		for _, bp := range r.bed {
			bedAcc[bp.idx].sum += bp.sum
			bedAcc[bp.idx].cov += uint64(bp.cov)
		}
		if o.Prog != nil {
			o.Prog.add(r.t.cbytes)
		}
		return nil
	}
	ahead := newTasksAhead(len(tasks), func(i int, need func(*BamFile, []Chunk)) {
		for k, f := range o.Files {
			need(f, tasks[i].chunks[k])
		}
	})
	if err := orderedRun(ctx, tasks, o.Threads, f0, ahead, work, consume); err != nil {
		return err
	}
	for _, sg := range o.Segs {
		if sg != nil && sg.spanning {
			for i := range sg.Units {
				if u := &sg.Units[i]; u.len > 0 {
					m := float32(float64(u.sum) / float64(u.len))
					u.minM, u.maxM = m, m
				}
			}
		}
	}
	if open != nil {
		if err := emit(open); err != nil {
			return err
		}
	}
	if wbuf != nil {
		if err := wbuf.Flush(); err != nil {
			return err
		}
	}
	o.BedAcc = bedAcc
	if o.ChrOut != nil {
		bw := bufio.NewWriter(o.ChrOut)
		fmt.Fprintln(bw, "#Chr\tLength\tCoveredSite\tTotalDepth\tCoverage(%)\tMeanDepth")
		for t, r := range f0.Refs {
			a := chrAcc[t]
			fmt.Fprintf(bw, "%s\t%d\t%d\t%d\t%.2f\t%.2f\n", r.Name, r.Len, a.cov, a.sum, pct(a.cov, r.Len), ratio(a.sum, r.Len))
		}
		if err := bw.Flush(); err != nil {
			return err
		}
	}
	if o.BedOut != nil {
		bw := bufio.NewWriter(o.BedOut)
		fmt.Fprintln(bw, "#Chr\tStart\tEnd\tRegionID\tLength\tCoveredSite\tTotalDepth\tCoverage(%)\tMeanDepth")
		for i, r := range o.Bed {
			a := bedAcc[i]
			name := f0.Refs[r.Tid].Name
			id := r.Name
			if id == "" {
				id = fmt.Sprintf("%s_%d_%d", name, r.Start+1, r.End)
			}
			L := r.End - r.Start
			fmt.Fprintf(bw, "%s\t%d\t%d\t%s\t%d\t%d\t%d\t%.2f\t%.2f\n", name, r.Start+1, r.End, id, L, a.cov, a.sum, pct(a.cov, L), ratio(a.sum, L))
		}
		if err := bw.Flush(); err != nil {
			return err
		}
	}
	return nil
}

// siteMatrix formats the per-base depths of several files. NA stands for
// positions a file does not have.
func (w *worker) siteMatrix(name string, t *xtask, o *ExportOpts, n, nf int) []byte {
	buf := w.site[:0]
	lim := w.lim[:0]
	for k := 0; k < nf; k++ {
		l := int64(0)
		if t.tids[k] >= 0 {
			l = o.Files[k].Refs[t.tids[k]].Len
		}
		lim = append(lim, l)
	}
	w.lim = lim
	for i := 0; i < n; i++ {
		if o.Site == 1 {
			any := false
			for k := 0; k < nf; k++ {
				if w.depths[k][i] != 0 {
					any = true
					break
				}
			}
			if !any {
				continue
			}
		}
		p := t.ts + int64(i)
		buf = append(buf, name...)
		buf = append(buf, '\t')
		buf = appendInt(buf, p+1)
		for k := 0; k < nf; k++ {
			buf = append(buf, '\t')
			if p >= lim[k] {
				buf = append(buf, "NA"...)
			} else {
				buf = appendInt(buf, int64(w.depths[k][i]))
			}
		}
		buf = append(buf, '\n')
	}
	w.site = buf
	return append([]byte(nil), buf...)
}

func gcd(a, b int64) int64 {
	for b != 0 {
		a, b = b, a%b
	}
	return a
}

// lcm of positive a and b, saturating above maxAlignedBin.
func lcm(a, b int64) int64 {
	g := gcd(a, b)
	if a/g > (maxAlignedBin+1)/b+1 {
		return maxAlignedBin + 1
	}
	return a / g * b
}

func pct(a uint64, l int64) float64 {
	if l <= 0 {
		return 0
	}
	return 100 * float64(a) / float64(l)
}

func ratio(a uint64, l int64) float64 {
	if l <= 0 {
		return 0
	}
	return float64(a) / float64(l)
}

// appendInts appends numbers, each with a tab before it.
func appendInts(b []byte, v ...int64) []byte {
	for _, x := range v {
		b = strconv.AppendInt(append(b, '\t'), x, 10)
	}
	return b
}

// formatRows writes rows 0 to n-1, which row appends to a buffer; several
// threads format them, a block each.
func formatRows(w io.Writer, n, threads int, row func(b []byte, i int) []byte) error {
	const block = 256
	threads = max(min(threads, (n+block-1)/block), 1)
	bufs := make([][]byte, threads)
	for i := 0; i < n; i += threads * block {
		var wg sync.WaitGroup
		for k := range bufs {
			format := func() {
				b := bufs[k][:0]
				for r := i + k*block; r < min(i+(k+1)*block, n); r++ {
					b = row(b, r)
				}
				bufs[k] = b
			}
			if k == threads-1 {
				format()
				break
			}
			wg.Add(1)
			go func() {
				defer wg.Done()
				format()
			}()
		}
		wg.Wait()
		for _, b := range bufs {
			if _, err := w.Write(b); err != nil {
				return err
			}
		}
	}
	return nil
}

func writeWinHeader(w io.Writer, o *ExportOpts, nf int) {
	gc := ""
	if o.GC != nil {
		gc = "\tGC(%)"
	}
	switch o.WinFmt {
	case "bedgraph":
		fmt.Fprintf(w, "track type=bedGraph name=\"%s\"\n", labelOf(o, 0))
	case "detail":
		fmt.Fprintf(w, "#Chr\tStart\tEnd\tLength\tCoveredSite\tTotalDepth\tCoverage(%%)\tMeanDepth\tMinDepth\tMaxDepth%s\n", gc)
	case "matrix":
		fmt.Fprint(w, "#Chr\tStart\tEnd")
		for k := 0; k < nf; k++ {
			fmt.Fprintf(w, "\t%s", labelOf(o, k))
		}
		fmt.Fprintf(w, "%s\n", gc)
	default:
		fmt.Fprintf(w, "#Chr\tStart\tEnd\tLength\tCoveredSite\tTotalDepth\tCoverage(%%)\tMeanDepth%s\n", gc)
	}
}

func labelOf(o *ExportOpts, k int) string {
	if k < len(o.Labels) && o.Labels[k] != "" {
		return o.Labels[k]
	}
	return o.Files[k].Name
}

// appendFix2 appends x with two decimals, as strconv.AppendFloat(b, x, 'f',
// 2, 64) does.
func appendFix2(b []byte, x float64) []byte { return appendFix(b, x, 2) }

// appendFix appends x with 2 to 4 decimals.
func appendFix(b []byte, x float64, decimals int) []byte {
	unit := [5]uint64{2: 100, 3: 1000, 4: 10000}[decimals]
	if x >= 0 && x < 1e5 {
		y := x * float64(unit) // off by less than 1e-7
		n := uint64(y)
		r := y - float64(n)
		if r > 0.5+1e-6 {
			n++
		} else if r > 0.5-1e-6 { // too close to call
			return strconv.AppendFloat(b, x, 'f', decimals, 64)
		}
		b = append(appendDec(b, n/unit), '.')
		for unit > 1 {
			n %= unit
			unit /= 10
			b = append(b, byte('0'+n/unit))
		}
		return b
	}
	return strconv.AppendFloat(b, x, 'f', decimals, 64)
}

func formatWin(b []byte, chr string, wr *winRec, o *ExportOpts, nf int) []byte {
	L := wr.end - wr.start
	mean := ratio(wr.sum, L)
	b = append(b, chr...)
	b = append(b, '\t')
	if o.WinFmt == "bedgraph" {
		b = appendInt(b, wr.start)
		b = append(b, '\t')
		b = appendInt(b, wr.end)
		b = append(b, '\t')
		if o.Bin == 1 {
			b = appendDec(b, wr.sum)
		} else {
			b = appendFix2(b, mean)
		}
		return append(b, '\n')
	}
	b = appendInt(b, wr.start+1)
	b = append(b, '\t')
	b = appendInt(b, wr.end)
	if o.WinFmt == "matrix" {
		for k := 0; k < nf; k++ {
			b = append(b, '\t')
			if wr.sums[k] == naSum {
				b = append(b, "NA"...)
			} else {
				b = appendFix2(b, ratio(wr.sums[k], L))
			}
		}
	} else {
		b = append(b, '\t')
		b = appendInt(b, L)
		b = append(b, '\t')
		b = appendDec(b, uint64(wr.cov))
		b = append(b, '\t')
		b = appendDec(b, wr.sum)
		b = append(b, '\t')
		b = appendFix2(b, pct(uint64(wr.cov), L))
		b = append(b, '\t')
		b = appendFix2(b, mean)
		if o.WinFmt == "detail" {
			b = append(b, '\t')
			b = appendDec(b, uint64(wr.mn))
			b = append(b, '\t')
			b = appendDec(b, uint64(wr.mx))
		}
	}
	if o.GC != nil {
		b = append(b, '\t')
		if wr.acgt > 0 {
			b = appendFix2(b, 100*float64(wr.gc)/float64(wr.acgt))
		} else {
			b = append(b, "NA"...)
		}
	}
	return append(b, '\n')
}

// orderedRun processes tasks in parallel and hands results to consume in
// task order, keeping at most a few tasks in flight to bound memory.
func orderedRun(ctx context.Context, tasks []*xtask, threads int, bf *BamFile, ahead *tasksAhead,
	work func(*worker, *xtask) *taskOut, consume func(*taskOut) error) error {
	ctx, cancel := context.WithCancel(ctx)
	defer cancel()
	n := len(tasks)
	res := make([]chan *taskOut, n)
	for i := range res {
		res[i] = make(chan *taskOut, 1)
	}
	inflight := make(chan struct{}, threads*3)
	jobs := make(chan int)
	go func() {
		defer close(jobs)
		for i := 0; i < n; i++ {
			select {
			case inflight <- struct{}{}:
			case <-ctx.Done():
				return
			}
			select {
			case jobs <- i:
			case <-ctx.Done():
				return
			}
		}
	}()
	var wg sync.WaitGroup
	for k := 0; k < threads; k++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			w := getWorker(bf)
			defer putWorker(w)
			for {
				var t0 time.Time
				if prof.on {
					t0 = time.Now()
				}
				i, ok := <-jobs
				if prof.on {
					prof.tWait.Add(int64(time.Since(t0))) // idle: waiting for the ordered consumer
					t0 = time.Now()
					w.fillNs = 0
				}
				if !ok {
					break
				}
				ahead.begin(i)
				r := work(w, tasks[i])
				if prof.on {
					prof.tReduce.Add(int64(time.Since(t0)) - w.fillNs)
				}
				w.flushProf()
				res[i] <- r
			}
		}()
	}
	defer wg.Wait()
	for i := 0; i < n; i++ {
		var r *taskOut
		select {
		case r = <-res[i]:
		case <-ctx.Done():
			return ctx.Err()
		}
		<-inflight
		res[i] = nil
		if r.err != nil {
			cancel()
			return r.err
		}
		var t0 time.Time
		if prof.on {
			t0 = time.Now()
		}
		if err := consume(r); err != nil {
			cancel()
			return err
		}
		if prof.on {
			prof.tConsume.Add(int64(time.Since(t0)))
		}
	}
	return nil
}

// splitRegionList splits "chr1:1,000-2,000,chr2" into regions: commas are
// also thousands separators, so a piece starting with exactly three digits
// that follows a region with coordinates continues that region.
func splitRegionList(s string) []string {
	var out []string
	for _, p := range strings.Split(s, ",") {
		p = strings.TrimSpace(p)
		if p == "" {
			continue
		}
		if k := len(out) - 1; k >= 0 && strings.Contains(out[k], ":") && len(p) >= 3 &&
			isDigits(p[:3]) && (len(p) == 3 || !isDigits(p[3:4])) {
			out[k] += "," + p
			continue
		}
		out = append(out, p)
	}
	return out
}

func isDigits(s string) bool {
	for i := 0; i < len(s); i++ {
		if s[i] < '0' || s[i] > '9' {
			return false
		}
	}
	return s != ""
}

// slideBuf is per-worker scratch space for sliding windows.
type slideBuf struct {
	sums     []uint64
	covs     []uint32
	mnq, mxq [][]int32 // per file: monotonic deques of task-local positions
	mnh, mxh []int     // deque heads
}

func (sb *slideBuf) reset(nf int) {
	if len(sb.sums) != nf {
		sb.sums, sb.covs = make([]uint64, nf), make([]uint32, nf)
		sb.mnq, sb.mxq = make([][]int32, nf), make([][]int32, nf)
		sb.mnh, sb.mxh = make([]int, nf), make([]int, nf)
	}
	clear(sb.sums)
	clear(sb.covs)
	for k := 0; k < nf; k++ {
		sb.mnq[k], sb.mxq[k] = sb.mnq[k][:0], sb.mxq[k][:0]
		sb.mnh[k], sb.mxh[k] = 0, 0
	}
}

// inARow is slide for windows that neither overlap nor leave gaps.
func (w *worker) inARow(t *xtask, rg Region, W int64, seq []byte, nf int, zero bool) []slideWin {
	k0, k1 := t.ts/W, (t.te-1)/W
	out := make([]slideWin, 0, k1-k0+1)
	fs := make([]fwin, int(k1-k0+1)*nf)
	for k := k0; k <= k1; k++ {
		s, e := max(k*W, t.ts), min((k+1)*W, t.te)
		rec := slideWin{Tid: t.tid, reg: t.reg, Idx: k, Start: s, End: e, wend: min((k+1)*W, rg.End), F: fs[:nf:nf]}
		fs = fs[nf:]
		for f := range rec.F {
			if zero {
				break
			}
			st := depStat(w.depths[f][s-t.ts : e-t.ts])
			rec.F[f] = fwin{Sum: st.sum, Cov: uint32(e-s) - st.zeros, Mn: st.mn, Mx: st.mx}
		}
		if seq != nil {
			for _, c := range seq[s-t.ts : e-t.ts] {
				rec.GC += uint32(gcTable[c])
				rec.ACGT += uint32(acgtTable[c])
			}
		}
		out = append(out, rec)
	}
	return out
}

// minCell is the least common divisor of window and step from which it pays
// to put the windows together from cells.
const minCell = 16

// slideCells is slide for windows and steps with a common divisor g: every
// window is a row of cells of g bases, whose statistics are computed once and
// many bases at a time. zero: there is no depth anywhere in the task.
func (w *worker) slideCells(t *xtask, rg Region, W, S, g int64, seq []byte, nf int, zero bool) []slideWin {
	ts, te := t.ts, t.te
	k0 := int64(0)
	if ts >= W {
		k0 = (ts-W)/S + 1
	}
	k1 := (te - 1) / S
	if k1 < k0 {
		return nil
	}
	nw := int(k1 - k0 + 1)
	out := make([]slideWin, 0, nw)
	fs := make([]fwin, nw*nf)
	c0 := ts / g
	nc := int((te-1)/g-c0) + 1
	if cap(w.cells) < nc*nf {
		w.cells = make([]fwin, nc*nf)
	}
	if seq != nil && cap(w.cellGC) < nc {
		w.cellGC = make([][2]uint32, nc)
	}
	cells, cgc := w.cells[:nc*nf], w.cellGC[:cap(w.cellGC)]
	for i := 0; i < nc; i++ {
		a, b := max((c0+int64(i))*g, ts)-ts, min((c0+int64(i)+1)*g, te)-ts
		for f := 0; f < nf; f++ {
			if zero {
				cells[i*nf+f] = fwin{}
				continue
			}
			st := depStat(w.depths[f][a:b])
			cells[i*nf+f] = fwin{Sum: st.sum, Cov: uint32(b-a) - st.zeros, Mn: st.mn, Mx: st.mx}
		}
		if seq != nil {
			var gc, acgt uint32
			for _, c := range seq[a:b] {
				gc += uint32(gcTable[c])
				acgt += uint32(acgtTable[c])
			}
			cgc[i] = [2]uint32{gc, acgt}
		}
	}
	sb := &w.sb
	sb.reset(nf)
	lo, hi := 0, 0 // cells [lo, hi) are in the running sums
	var gc, acgt uint32
	for k := k0; k <= k1; k++ {
		ws := k * S
		la, lb := max(int(ws/g-c0), 0), min(int((ws+W)/g-c0), nc)
		if la >= hi { // no overlap with the previous window (step > window)
			sb.reset(nf)
			gc, acgt = 0, 0
			lo, hi = la, la
		}
		for ; hi < lb; hi++ {
			for f := 0; f < nf; f++ {
				c := &cells[hi*nf+f]
				sb.sums[f] += c.Sum
				sb.covs[f] += c.Cov
				q := sb.mnq[f]
				for len(q) > sb.mnh[f] && cells[int(q[len(q)-1])*nf+f].Mn >= c.Mn {
					q = q[:len(q)-1]
				}
				sb.mnq[f] = append(q, int32(hi))
				q = sb.mxq[f]
				for len(q) > sb.mxh[f] && cells[int(q[len(q)-1])*nf+f].Mx <= c.Mx {
					q = q[:len(q)-1]
				}
				sb.mxq[f] = append(q, int32(hi))
			}
			if seq != nil {
				gc += cgc[hi][0]
				acgt += cgc[hi][1]
			}
		}
		for ; lo < la; lo++ {
			for f := 0; f < nf; f++ {
				sb.sums[f] -= cells[lo*nf+f].Sum
				sb.covs[f] -= cells[lo*nf+f].Cov
			}
			if seq != nil {
				gc -= cgc[lo][0]
				acgt -= cgc[lo][1]
			}
		}
		rec := slideWin{Tid: t.tid, reg: t.reg, Idx: k, Start: max(ws, ts), End: min(ws+W, te), wend: min(ws+W, rg.End),
			F: fs[len(out)*nf : (len(out)+1)*nf : (len(out)+1)*nf], GC: gc, ACGT: acgt}
		for f := 0; f < nf; f++ {
			for sb.mnq[f][sb.mnh[f]] < int32(la) {
				sb.mnh[f]++
			}
			for sb.mxq[f][sb.mxh[f]] < int32(la) {
				sb.mxh[f]++
			}
			rec.F[f] = fwin{Sum: sb.sums[f], Cov: sb.covs[f], Mn: cells[int(sb.mnq[f][sb.mnh[f]])*nf+f].Mn, Mx: cells[int(sb.mxq[f][sb.mxh[f]])*nf+f].Mx}
		}
		out = append(out, rec)
	}
	return out
}

// slide computes, for every window overlapping task t, the statistics of
// its part inside the task. Window k is [k*S, k*S+W) on the chromosome,
// clipped to region rg (bedtools makewindows -g -w W -s S, then clipped).
// The window bounds only move forward, so running sums and monotonic
// deques (minimum and maximum) give each part in O(1) amortized time.
func (w *worker) slide(t *xtask, rg Region, W, S int64, seq []byte, nf int, minmax bool) []slideWin {
	ts, te := t.ts, t.te
	k0 := int64(0)
	if ts >= W {
		k0 = (ts-W)/S + 1
	}
	k1 := (te - 1) / S
	if k1 < k0 {
		return nil
	}
	nw := int(k1 - k0 + 1)
	out := make([]slideWin, 0, nw)
	fs := make([]fwin, nw*nf)
	sb := &w.sb
	sb.reset(nf)
	lo, hi := 0, 0 // task-local [lo, hi) in the running sums
	var gc, acgt uint32
	for k := k0; k <= k1; k++ {
		ws := k * S
		la, lb := int(max(ws, ts)-ts), int(min(ws+W, te)-ts)
		if la >= hi { // no overlap with the previous window (step > window)
			sb.reset(nf)
			gc, acgt = 0, 0
			lo, hi = la, la
		}
		for ; hi < lb; hi++ {
			for f := 0; f < nf; f++ {
				dv := w.depths[f][hi]
				d := uint32(dv)
				sb.sums[f] += uint64(d)
				sb.covs[f] += (d | -d) >> 31
				if minmax {
					dep := w.depths[f]
					q := sb.mnq[f]
					for len(q) > sb.mnh[f] && dep[q[len(q)-1]] >= dv {
						q = q[:len(q)-1]
					}
					sb.mnq[f] = append(q, int32(hi))
					q = sb.mxq[f]
					for len(q) > sb.mxh[f] && dep[q[len(q)-1]] <= dv {
						q = q[:len(q)-1]
					}
					sb.mxq[f] = append(q, int32(hi))
				}
			}
			if seq != nil {
				gc += uint32(gcTable[seq[hi]])
				acgt += uint32(acgtTable[seq[hi]])
			}
		}
		for ; lo < la; lo++ {
			for f := 0; f < nf; f++ {
				d := uint32(w.depths[f][lo])
				sb.sums[f] -= uint64(d)
				sb.covs[f] -= (d | -d) >> 31
			}
			if seq != nil {
				gc -= uint32(gcTable[seq[lo]])
				acgt -= uint32(acgtTable[seq[lo]])
			}
		}
		rec := slideWin{Tid: t.tid, reg: t.reg, Idx: k, Start: ts + int64(la), End: ts + int64(lb), wend: min(ws+W, rg.End),
			F: fs[len(out)*nf : (len(out)+1)*nf : (len(out)+1)*nf], GC: gc, ACGT: acgt}
		for f := 0; f < nf; f++ {
			fw := fwin{Sum: sb.sums[f], Cov: sb.covs[f]}
			if minmax {
				for sb.mnq[f][sb.mnh[f]] < int32(la) {
					sb.mnh[f]++
				}
				for sb.mxq[f][sb.mxh[f]] < int32(la) {
					sb.mxh[f]++
				}
				fw.Mn, fw.Mx = uint32(w.depths[f][sb.mnq[f][sb.mnh[f]]]), uint32(w.depths[f][sb.mxq[f][sb.mxh[f]]])
				// drop consumed heads now and then so the deques stay small
				if h := sb.mnh[f]; h > 1024 && h*2 > len(sb.mnq[f]) {
					sb.mnq[f] = append(sb.mnq[f][:0], sb.mnq[f][h:]...)
					sb.mnh[f] = 0
				}
				if h := sb.mxh[f]; h > 1024 && h*2 > len(sb.mxq[f]) {
					sb.mxq[f] = append(sb.mxq[f][:0], sb.mxq[f][h:]...)
					sb.mxh[f] = 0
				}
			}
			rec.F[f] = fw
		}
		out = append(out, rec)
	}
	return out
}
