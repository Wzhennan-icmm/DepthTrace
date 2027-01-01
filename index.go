package main

import (
	"bytes"
	"cmp"
	"context"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"runtime"
	"slices"
	"sort"
	"strings"
	"sync"
	"sync/atomic"
)

type Chunk struct{ Beg, End uint64 }

type RefIndex struct {
	Bins     []indexBin // sorted by number
	Chunks   []Chunk    // of all bins
	Lin      []uint64   // BAI linear index (16 kb windows)
	Mapped   uint64
	Unmapped uint64
	BegOff   uint64 // virtual offset of the first record (from the meta bin)
	EndOff   uint64
	HasMeta  bool
	slices   []craiRange // CRAI: instead of bins
}

// indexBin is a bin with alignments and the place of its chunks.
type indexBin struct {
	num   uint32
	at, n int32
	loff  uint64 // CSI only
}

func (ri *RefIndex) chunks(b *indexBin) []Chunk { return ri.Chunks[b.at : b.at+b.n : b.at+b.n] }

// add puts a bin behind the others.
func (ri *RefIndex) add(num uint32, chunks ...Chunk) {
	ri.Bins = append(ri.Bins, indexBin{num: num, at: int32(len(ri.Chunks)), n: int32(len(chunks))})
	ri.Chunks = append(ri.Chunks, chunks...)
}

// from returns the place of the first bin with a number of at least n.
func (ri *RefIndex) from(n uint32) int {
	return sort.Search(len(ri.Bins), func(i int) bool { return ri.Bins[i].num >= n })
}

// sortBins brings the bins into the order of their numbers.
func (ri *RefIndex) sortBins() {
	last, sorted := uint32(0), true
	for i := range ri.Bins {
		n := ri.Bins[i].num
		sorted = sorted && n >= last
		last = max(last, n)
	}
	if sorted {
		return
	}
	if n := len(ri.Bins); n > 500 && int(last) < 100*n { // each to its place, then close the gaps
		at := make([]int32, last+1)
		for i := range ri.Bins {
			if at[ri.Bins[i].num] != 0 { // twice: only in damaged files
				at = nil
				break
			}
			at[ri.Bins[i].num] = int32(i) + 1
		}
		if at != nil {
			out := make([]indexBin, 0, n)
			for _, i := range at {
				if i > 0 {
					out = append(out, ri.Bins[i-1])
				}
			}
			ri.Bins = out
			return
		}
	}
	slices.SortStableFunc(ri.Bins, func(a, b indexBin) int { return cmp.Compare(a.num, b.num) })
}

type Index struct {
	Kind     string // BAI, CSI or CRAI
	MinShift uint
	Depth    uint
	Refs     []RefIndex
	NoCoor   uint64
	crai     []craiEntry // CRAI only: its lines
	ownSpans bool        // CRAI: the spans come from the alignments, see shortSpans
	lines    *craiLines  // CRAI: what of it has been compared with the file
	exact    bool        // CRAI: all of the spans do
	own      bool        // made from the data, or compared with all of them
}

// binStart is the number of the first bin of every level.
var binStart = func() (t [16]int64) {
	for l := range t {
		t[l] = (1<<(3*l) - 1) / 7
	}
	return
}()

func binFirst(l uint) int64 { return binStart[l&15] }

// binRange returns the positions of a bin.
func (ix *Index) binRange(num uint32) (beg, end int64) {
	l := uint(0)
	for l < ix.Depth && int64(num) >= binFirst(l+1) {
		l++
	}
	return ix.levelRange(num, l)
}

// levelRange is binRange for a bin of level l.
func (ix *Index) levelRange(num uint32, l uint) (beg, end int64) {
	s := ix.MinShift + 3*(ix.Depth-l)
	beg = (int64(num) - binFirst(l)) << s
	return beg, beg + 1<<s
}

func reg2bin(beg, end int64, minShift, depth uint) uint32 {
	end--
	s := minShift
	t := binFirst(depth)
	for l := depth; l > 0; l-- {
		if beg>>s == end>>s {
			return uint32(t + beg>>s)
		}
		s += 3
		t -= 1 << ((l - 1) * 3)
	}
	return 0
}

func (ix *Index) metaBin() uint32 { return uint32(binFirst(ix.Depth+1) + 1) }

// LoadIndex reads a .bai or .csi file.
func LoadIndex(path string) (*Index, error) {
	raw, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	if raw, err = gunzipFile(raw); err != nil { // CSI is BGZF-compressed
		return nil, fmt.Errorf("索引文件损坏或没有写完（%v）", err)
	}
	if len(raw) < 8 {
		return nil, errors.New("索引文件是空的或没有写完")
	}
	r := &byteReader{b: raw}
	magic := string(r.next(4))
	ix := &Index{}
	switch magic {
	case "BAI\x01":
		ix.Kind, ix.MinShift, ix.Depth = "BAI", 14, 5
	case "CSI\x01":
		ix.Kind = "CSI"
		ix.MinShift = uint(r.i32())
		ix.Depth = uint(r.i32())
		laux := int(r.i32())
		r.next(laux)
		if ix.MinShift < 1 || ix.MinShift > 30 || ix.Depth > 12 {
			return nil, errors.New("CSI 参数异常")
		}
	default:
		return nil, errors.New("不是 BAI/CSI 索引文件")
	}
	nref := int(r.i32())
	if nref < 0 || nref > 50_000_000 {
		return nil, errors.New("索引中参考序列数量异常")
	}
	// find the parts of the references, then read them side by side
	ix.Refs = make([]RefIndex, nref)
	parts := make([]indexPart, nref)
	for i := range parts {
		if parts[i] = r.indexPart(ix); r.err != nil {
			return nil, errors.New("索引文件不完整（没有写完或没有复制完）")
		}
	}
	if len(r.b)-r.p >= 8 {
		ix.NoCoor = r.u64()
	}
	return ix, inParallel(nref, runtime.GOMAXPROCS(0), func(i int) error {
		ix.Refs[i].read(ix, &parts[i])
		return nil
	})
}

// indexPart is what an index file has about a reference sequence.
type indexPart struct {
	b            []byte // from its first bin on
	bins, chunks int
	lin          int // where the linear index begins
}

// indexPart skips the bins of a reference.
func (r *byteReader) indexPart(ix *Index) (p indexPart) {
	p.bins = int(r.i32())
	start, head := r.p, 8
	if ix.Kind == "CSI" {
		head = 16
	}
	for j := 0; j < p.bins && r.err == nil; j++ {
		n := int(int32(le32(r.next(head)[head-4:])))
		if n < 0 || n > len(r.b)/16 {
			r.err = io.ErrUnexpectedEOF
			return
		}
		r.next(16 * n)
		p.chunks += n
	}
	p.lin = r.p - start
	if ix.Kind == "BAI" {
		n := int(r.i32())
		if n < 0 || n > len(r.b)/8 {
			r.err = io.ErrUnexpectedEOF
			return
		}
		r.next(8 * n)
	}
	if r.err == nil && p.bins >= 0 {
		p.b = r.b[start:r.p]
	}
	return
}

// read takes the bins of a reference from its part of the file.
func (ri *RefIndex) read(ix *Index, p *indexPart) {
	b, meta := p.b, ix.metaBin()
	if p.bins > 0 {
		ri.Bins = make([]indexBin, 0, p.bins)
	}
	ri.Chunks = make([]Chunk, 0, p.chunks)
	for j := 0; j < p.bins; j++ {
		num, loff := le32(b), uint64(0)
		if b = b[4:]; ix.Kind == "CSI" {
			loff, b = le64(b), b[8:]
		}
		n := int(le32(b))
		b = b[4:]
		if num == meta {
			for k := 0; k < n; k++ {
				x, y := le64(b[16*k:]), le64(b[16*k+8:])
				if k == 0 {
					ri.BegOff, ri.EndOff = x, y
				} else if k == 1 {
					ri.Mapped, ri.Unmapped = x, y
				}
			}
			ri.HasMeta = true
		} else {
			ri.Bins = append(ri.Bins, indexBin{num, int32(len(ri.Chunks)), int32(n), loff})
			for k := 0; k < n; k++ {
				ri.Chunks = append(ri.Chunks, Chunk{le64(b[16*k:]), le64(b[16*k+8:])})
			}
		}
		b = b[16*n:]
	}
	ri.sortBins()
	if ix.Kind == "BAI" {
		b = b[4:]
		ri.Lin = make([]uint64, len(b)/8)
		for k := range ri.Lin {
			ri.Lin[k] = le64(b[8*k:])
		}
	}
}

type byteReader struct {
	b   []byte
	p   int
	err error
}

func (r *byteReader) next(n int) []byte {
	if r.err != nil || n < 0 || r.p+n > len(r.b) {
		r.err = io.ErrUnexpectedEOF
		return make([]byte, max(n, 0))
	}
	s := r.b[r.p : r.p+n]
	r.p += n
	return s
}
func (r *byteReader) i32() int32  { return int32(le32(r.next(4))) }
func (r *byteReader) u32() uint32 { return le32(r.next(4)) }
func (r *byteReader) u64() uint64 { return le64(r.next(8)) }

// minOffset returns a virtual offset before which no record can overlap a
// region starting at beg.
func (ix *Index) minOffset(ri *RefIndex, beg int64) uint64 {
	if ix.Kind != "CSI" {
		if len(ri.Lin) == 0 {
			return 0
		}
		w := beg >> 14
		if w >= int64(len(ri.Lin)) {
			w = int64(len(ri.Lin)) - 1
		}
		return ri.Lin[w]
	}
	// CSI: loffset of the closest existing bin at or before beg (finest level first)
	bin := uint32(binFirst(ix.Depth) + beg>>ix.MinShift)
	for {
		if i := ri.from(bin); i < len(ri.Bins) && ri.Bins[i].num == bin {
			return ri.Bins[i].loff
		}
		if bin == 0 {
			return 0
		}
		parent := (bin - 1) >> 3
		if bin > parent<<3+1 {
			bin--
		} else {
			bin = parent
		}
	}
}

// nearEnd returns the file offset of the block with the first alignment that
// overlaps position end, as far as the index knows (0 = unknown). A scan of
// the region before end stops soon after it.
func (ix *Index) nearEnd(tid int, end int64) int64 {
	if tid < 0 || tid >= len(ix.Refs) || len(ix.Refs[tid].Bins) == 0 || end >= int64(1)<<(ix.MinShift+3*ix.Depth) {
		return 0
	}
	return int64(ix.minOffset(&ix.Refs[tid], end) >> 16)
}

// Query returns the merged, sorted chunks that may contain records
// overlapping [beg, end) on reference tid.
func (ix *Index) Query(tid int, beg, end int64) []Chunk {
	if ix == nil || tid < 0 || tid >= len(ix.Refs) || end <= beg {
		return nil
	}
	ri := &ix.Refs[tid]
	if ix.Kind == "CRAI" {
		return ri.querySlices(beg, end)
	}
	if len(ri.Bins) == 0 {
		return nil
	}
	if beg < 0 {
		beg = 0
	}
	maxPos := int64(1) << (ix.MinShift + 3*ix.Depth)
	if end > maxPos {
		end = maxPos
	}
	if beg >= end {
		return nil
	}
	minOff := ix.minOffset(ri, beg)
	var out []Chunk
	t, s := int64(0), ix.MinShift+3*ix.Depth // first bin of a level, log2 of its width
	for l := uint(0); l <= ix.Depth; l++ {
		first, last := uint32(t+beg>>s), uint32(t+(end-1)>>s)
		for i := ri.from(first); i < len(ri.Bins) && ri.Bins[i].num <= last; i++ {
			for _, c := range ri.chunks(&ri.Bins[i]) {
				if c.End > minOff {
					c.Beg = max(c.Beg, minOff)
					out = append(out, c)
				}
			}
		}
		t += 1 << (3 * l)
		s -= 3
	}
	if len(out) == 0 {
		return nil
	}
	sort.Slice(out, func(i, j int) bool { return out[i].Beg < out[j].Beg })
	m := out[:1]
	for _, c := range out[1:] {
		last := &m[len(m)-1]
		// merge overlapping chunks and chunks that continue in the same block
		if c.Beg <= last.End || c.Beg>>16 == last.End>>16 {
			if c.End > last.End {
				last.End = c.End
			}
		} else {
			m = append(m, c)
		}
	}
	return m
}

// ---------------------------------------------------------------------------
// Index building (for BAM files without .bai): sequential scan with parallel
// block decompression, then BAI (or CSI when a reference is > 512 Mb).

type idxBuilder struct {
	minShift, depth uint
	refs            []RefIndex
	bins            []map[uint32][]Chunk
	lin             [][]uint64
	noCoor          uint64
	curTid          int
	lastPos         int64
	saveBin         uint32
	saveOff         uint64
	lastOff         uint64
	haveSave        bool
}

func (b *idxBuilder) finishRef() {
	if b.curTid < 0 {
		return
	}
	if b.haveSave {
		b.bins[b.curTid][b.saveBin] = append(b.bins[b.curTid][b.saveBin], Chunk{b.saveOff, b.lastOff})
	}
	b.refs[b.curTid].EndOff = b.lastOff
	b.haveSave = false
}

func (b *idxBuilder) push(tid int, pos, end int64, unmapped bool, beg, endOff uint64) error {
	if tid < 0 {
		b.noCoor++
		return nil
	}
	if tid != b.curTid {
		if tid < b.curTid {
			return errors.New("BAM 未按坐标排序（请先 samtools sort）")
		}
		b.finishRef()
		b.curTid = tid
		b.lastPos = -1
		ri := &b.refs[tid]
		b.bins[tid] = map[uint32][]Chunk{}
		ri.HasMeta = true
		ri.BegOff = beg
	}
	if pos < b.lastPos {
		return errors.New("BAM 未按坐标排序（请先 samtools sort）")
	}
	b.lastPos = pos
	ri := &b.refs[tid]
	if unmapped {
		ri.Unmapped++
	} else {
		ri.Mapped++
	}
	bin := reg2bin(pos, end, b.minShift, b.depth)
	if !b.haveSave || bin != b.saveBin {
		if b.haveSave {
			b.bins[tid][b.saveBin] = append(b.bins[tid][b.saveBin], Chunk{b.saveOff, beg})
		}
		b.saveBin, b.saveOff, b.haveSave = bin, beg, true
	}
	w0, w1 := pos>>b.minShift, (end-1)>>b.minShift
	lin := b.lin[tid]
	for int64(len(lin)) <= w1 {
		lin = append(lin, ^uint64(0))
	}
	for w := w0; w <= w1; w++ {
		if lin[w] == ^uint64(0) {
			lin[w] = beg
		}
	}
	b.lin[tid] = lin
	b.lastOff = endOff
	return nil
}

func (b *idxBuilder) finish(kind string) *Index {
	b.finishRef()
	ix := &Index{Kind: kind, MinShift: b.minShift, Depth: b.depth, Refs: b.refs, NoCoor: b.noCoor}
	for t := range ix.Refs {
		ri := &ix.Refs[t]
		lin := b.lin[t]
		l := 0
		for ; l < len(lin) && lin[l] == ^uint64(0); l++ {
			lin[l] = ri.BegOff
		}
		for ; l < len(lin); l++ {
			if lin[l] == ^uint64(0) {
				lin[l] = lin[l-1]
			}
		}
		// merge chunks within each bin that continue in the same block
		for bin, ch := range b.bins[t] {
			m := ch[:1]
			for _, c := range ch[1:] {
				if c.Beg>>16 == m[len(m)-1].End>>16 {
					m[len(m)-1].End = c.End
				} else {
					m = append(m, c)
				}
			}
			ri.add(bin, m...)
		}
		ri.sortBins()
		if ri.Lin = lin; kind == "CSI" {
			ri.linToLoff(b.depth)
		}
	}
	return ix
}

// linToLoff replaces the linear index by the offsets that CSI has for every
// bin: where the alignments of its first window begin.
func (ri *RefIndex) linToLoff(depth uint) {
	for i := range ri.Bins {
		b := &ri.Bins[i]
		l := uint(0) // the level of the bin
		for x := int64(b.num); x > 0; x = (x - 1) >> 3 {
			l++
		}
		b.loff = 0
		if w := (int64(b.num) - binFirst(l)) << (3 * (depth - l)); w < int64(len(ri.Lin)) {
			b.loff = ri.Lin[w]
		}
	}
	ri.Lin = nil
}

// BuildIndex scans the whole file once and builds an index in memory.
func (bf *BamFile) BuildIndex(ctx context.Context, threads int, prog *Progress) (ix *Index, err error) {
	if bf.cutShort != nil {
		return nil, bf.cutShort
	}
	if bf.cram != nil {
		distrusted.Lock()
		all := distrusted.spans[bf.Path]
		distrusted.Unlock()
		ix, err = bf.buildCrai(ctx, threads, prog, all)
	} else {
		ix, err = bf.buildBai(ctx, threads, prog, nil)
	}
	if err == nil {
		ix.own = true
	}
	return
}

// buildBai is BuildIndex for BAM files. each is called for every record.
func (bf *BamFile) buildBai(ctx context.Context, threads int, prog *Progress, each func(tid int, pos, end int64, unmapped bool, voff uint64)) (*Index, error) {
	var maxLen int64
	for _, r := range bf.Refs {
		maxLen = max(maxLen, r.Len)
	}
	kind, minShift, depth := "BAI", uint(14), uint(5)
	if maxLen > 1<<29 {
		kind = "CSI"
		depth = 0
		for s := int64(1) << minShift; maxLen+256 > s; s <<= 3 {
			depth++
		}
	}
	b := &idxBuilder{minShift: minShift, depth: depth, refs: make([]RefIndex, len(bf.Refs)), bins: make([]map[uint32][]Chunk, len(bf.Refs)),
		lin: make([][]uint64, len(bf.Refs)), curTid: -1}
	if prog != nil {
		prog.setTotal(bf.Size)
	}
	var perr error
	err := bf.parallelScan(ctx, bf.FirstVoff, threads, prog, func(rec []byte, beg, end uint64) bool {
		tid := int(int32(le32(rec[0:])))
		pos := int64(int32(le32(rec[4:])))
		if tid >= len(bf.Refs) {
			perr = fmt.Errorf("记录的参考序列编号 %d 超出范围", tid)
			return false
		}
		var rend int64
		if tid >= 0 {
			rend = recordEnd(rec, pos)
		}
		unmapped := le16(rec[14:])&fUnmapped != 0
		if err := b.push(tid, pos, rend, unmapped, beg, end); err != nil {
			perr = err
			return false
		}
		if each != nil {
			each(tid, pos, rend, unmapped, beg)
		}
		return true
	})
	if err == nil {
		err = perr
	}
	if err != nil {
		return nil, err
	}
	return b.finish(kind), nil
}

// scanBatch is a number of consecutive blocks on their way through
// parallelScan.
type scanBatch struct {
	chunk *scanChunk
	blks  []readBlock // start and end: position in mem
	jobs  []infJob
	mem   []byte // window, then the decompressed blocks
	n     int    // end of the data in mem
	csize int64
	err   error
	done  chan struct{}
}

// scanChunk is a part of the file; its last batch gives it back.
type scanChunk struct {
	buf  []byte
	refs atomic.Int32
}

var (
	scanChunkPool = sync.Pool{New: func() any {
		return &scanChunk{buf: make([]byte, scanChunkSize+bgzfMaxBlock+inSlack)}
	}}
	scanBatchPool = sync.Pool{New: func() any { return new(scanBatch) }}
)

const scanChunkSize = 2 << 20

func (c *scanChunk) release() {
	if c.refs.Add(-1) == 0 {
		scanChunkPool.Put(c)
	}
}

// parallelScan reads all records from voffset start to EOF. Blocks are
// located sequentially and decompressed by a pool of goroutines; records are
// delivered in file order with their start and end virtual offsets.
func (bf *BamFile) parallelScan(ctx context.Context, start uint64, threads int, prog *Progress,
	fn func(rec []byte, beg, end uint64) bool) error {
	if bf.cram != nil {
		return bf.cramScanAll(ctx, start, threads, prog, cnName|cnMate|cnRG, fn)
	}
	if threads < 1 {
		threads = 1
	}
	ctx, cancel := context.WithCancel(ctx)
	defer cancel()
	work := make(chan *scanBatch, threads*2+2)
	order := make(chan *scanBatch, threads*2+2)
	var rerr atomic.Value
	go func() { // reader: split the file into blocks without decompressing
		defer close(work)
		defer close(order)
		if err := bf.scanBlocks(ctx, int64(start>>16), work, order); err != nil {
			rerr.Store(err)
		}
	}()
	var wg sync.WaitGroup
	for i := 0; i < threads; i++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			var z inflater
			for bt := range work {
				z.decode(bt.jobs)
				for k := range bt.jobs {
					if err := bt.jobs[k].err; err != nil {
						bt.err = fmt.Errorf("解压 BGZF 块 @%d 失败: %w", bt.blks[k].coff, err)
						break
					}
				}
				bt.chunk.release()
				close(bt.done)
			}
		}()
	}
	defer wg.Wait()
	defer cancel()

	// consumer: records in order
	var pend []byte // a record that is not complete yet, with its length prefix
	var pendVoff uint64
	skip := int(start & 0xffff)
	badLen := func(coff int64) error { return fmt.Errorf("BAM 记录长度异常 @ %d", coff) }
	for bt := range order {
		<-bt.done
		if bt.err != nil {
			return bt.err
		}
		if ctx.Err() != nil {
			return ctx.Err()
		}
		mem, n := bt.mem, bt.n
		p := window + min(skip, bt.blks[0].end-window)
		skip = 0
		cur := 0
		// endOff is the virtual offset after a record that ends at q; like
		// htslib, the end of a block is the start of the next
		endOff := func(q int) uint64 {
			for q > bt.blks[cur].end {
				cur++
			}
			b := &bt.blks[cur]
			if q == b.end {
				return uint64(b.coff+b.csize) << 16
			}
			return uint64(b.coff)<<16 | uint64(q-b.start)
		}
		// the record that began in an earlier batch
		for len(pend) > 0 && p < n {
			want := 4
			if len(pend) >= 4 {
				bs := int(int32(le32(pend)))
				if bs < 32 || bs > 1<<30 {
					return badLen(bt.blks[0].coff)
				}
				want = 4 + bs
			}
			k := min(want-len(pend), n-p)
			pend = append(pend, mem[p:p+k]...)
			p += k
			if want > 4 && len(pend) == want {
				if !fn(pend[4:], pendVoff, endOff(p)) {
					return nil
				}
				pend = pend[:0]
			}
		}
		for p < n {
			for p >= bt.blks[cur].end {
				cur++
			}
			voff := uint64(bt.blks[cur].coff)<<16 | uint64(p-bt.blks[cur].start)
			q, err := recordAt(mem, p, n)
			if err != nil {
				return badLen(bt.blks[cur].coff)
			}
			if q == 0 {
				pend = append(pend, mem[p:n]...)
				pendVoff = voff
				break
			}
			if !fn(mem[p+4:q:q], voff, endOff(q)) {
				return nil
			}
			p = q
		}
		if prog != nil {
			prog.add(bt.csize)
		}
		scanBatchPool.Put(bt)
	}
	if e, ok := rerr.Load().(error); ok && e != nil {
		return e
	}
	return nil
}

// scanBlocks reads the file from offset off on and sends its blocks, in
// batches, to both channels.
func (bf *BamFile) scanBlocks(ctx context.Context, off int64, work, order chan<- *scanBatch) error {
	var rest []byte // an incomplete block at the end of the last chunk
	at := off       // file offset of what comes next, rest included
	var look lookAhead
	for at < bf.Size {
		c := scanChunkPool.Get().(*scanChunk)
		c.refs.Store(1)
		n := copy(c.buf, rest)
		want := min(int64(scanChunkSize), bf.Size-at-int64(n))
		look.at(bf.f, at+int64(n), want, bf.Size)
		m, err := bf.f.ReadAt(c.buf[n:n+int(want)], at+int64(n))
		if int64(m) < want {
			c.release()
			if err == nil || err == io.EOF {
				err = io.ErrUnexpectedEOF
			}
			return fmt.Errorf("读取文件 @%d: %w", at+int64(n)+int64(m), err)
		}
		n += m
		last := at+int64(n) >= bf.Size
		p := 0
		for p < n {
			bt := scanBatchPool.Get().(*scanBatch)
			bt.blks, bt.jobs, bt.n, bt.csize, bt.err = bt.blks[:0], bt.jobs[:0], window, 0, nil
			bt.chunk, bt.done = c, make(chan struct{})
			if bt.mem == nil {
				bt.mem = make([]byte, window+maxBatch*bgzfMaxBlock)
			}
			var bad error
			more := false // the next block is not complete in this chunk
			for p < n && len(bt.blks) < useBatch {
				coff := at + int64(p)
				bsize, hlen, err := bgzfHeader(c.buf[p:n])
				if err == io.ErrUnexpectedEOF || err == nil && p+bsize > n {
					if more = true; last {
						bad = fmt.Errorf("文件在 %d 处被截断", coff)
					}
					break
				}
				if err != nil {
					bad = fmt.Errorf("BGZF 块头错误 @%d: %v", coff, err)
					break
				}
				foot := c.buf[p+bsize-8:]
				isize := int(le32(foot[4:]))
				if isize > bgzfMaxBlock {
					bad = fmt.Errorf("解压 BGZF 块 @%d 失败: %w", coff, errCorrupt)
					break
				}
				bt.blks = append(bt.blks, readBlock{coff: coff, csize: int64(bsize), start: bt.n, end: bt.n + isize})
				bt.jobs = append(bt.jobs, infJob{in: c.buf[p+hlen : p+bsize-8], out: bt.mem[bt.n : bt.n+isize], crc: le32(foot), check: true})
				bt.n += isize
				bt.csize += int64(bsize)
				p += bsize
			}
			if len(bt.blks) > 0 {
				c.refs.Add(1)
				select {
				case work <- bt:
				case <-ctx.Done():
					return nil
				}
				select {
				case order <- bt:
				case <-ctx.Done():
					return nil
				}
			}
			if bad != nil {
				c.release()
				return bad
			}
			if more {
				break
			}
		}
		rest = append(rest[:0], c.buf[p:n]...)
		at += int64(p)
		c.release()
	}
	return nil
}

// WriteIndex writes the index in its own format (BAI raw, CSI
// BGZF-compressed, CRAI gzipped text).
func (ix *Index) WriteIndex(path string) error {
	var buf bytes.Buffer
	if ix.Kind == "CRAI" {
		if err := ix.writeCrai(&buf); err != nil {
			return err
		}
		return writeWhole(path, func(f *os.File) error {
			_, err := f.Write(buf.Bytes())
			return err
		})
	}
	w := func(v any) { binary.Write(&buf, binary.LittleEndian, v) }
	if ix.Kind == "BAI" {
		buf.WriteString("BAI\x01")
	} else {
		buf.WriteString("CSI\x01")
		w(int32(ix.MinShift))
		w(int32(ix.Depth))
		w(int32(0))
	}
	w(int32(len(ix.Refs)))
	meta := ix.metaBin()
	for _, ri := range ix.Refs {
		n := len(ri.Bins)
		if ri.HasMeta {
			n++
		}
		w(int32(n))
		for _, b := range ri.Bins {
			w(b.num)
			if ix.Kind == "CSI" {
				w(b.loff)
			}
			w(b.n)
			w(ri.chunks(&b))
		}
		if ri.HasMeta {
			w(meta)
			if ix.Kind == "CSI" {
				w(uint64(0))
			}
			w(int32(2))
			w(ri.BegOff)
			w(ri.EndOff)
			w(ri.Mapped)
			w(ri.Unmapped)
		}
		if ix.Kind == "BAI" {
			w(int32(len(ri.Lin)))
			for _, v := range ri.Lin {
				w(v)
			}
		}
	}
	w(ix.NoCoor)
	return writeWhole(path, func(f *os.File) (err error) {
		if ix.Kind == "CSI" {
			bw := newBGZFWriter(f, 4)
			bw.Write(buf.Bytes())
			return bw.Close()
		}
		_, err = f.Write(buf.Bytes())
		return err
	})
}

// writeWhole writes a file under another name first, so that it is never seen
// half written.
func writeWhole(path string, fn func(f *os.File) error) error {
	tmp := path + ".tmp"
	f, err := os.Create(tmp)
	if err != nil {
		return err
	}
	err = fn(f)
	if cerr := f.Close(); err == nil {
		err = cerr
	}
	if err != nil {
		os.Remove(tmp)
		return err
	}
	return os.Rename(tmp, path)
}

// indexCandidates lists possible index paths for a BAM or CRAM file.
func indexCandidates(bam string, cram bool) []string {
	if cram {
		return []string{bam + ".crai", strings.TrimSuffix(bam, ".cram") + ".crai"}
	}
	base := strings.TrimSuffix(bam, ".bam")
	return []string{bam + ".csi", bam + ".bai", base + ".csi", base + ".bai"}
}

func (bf *BamFile) readIndex(path string) (*Index, error) {
	if bf.cram != nil {
		return bf.readCrai(path)
	}
	return LoadIndex(path)
}

// loadIndex looks for an index file and takes the first one that fits the
// file, see fits. Files that do not fit stay as they are.
func (bf *BamFile) loadIndex() {
	note := ""
	for _, p := range indexCandidates(bf.Path, bf.cram != nil) {
		if p == bf.Path {
			continue
		}
		if _, err := os.Stat(p); err != nil {
			continue
		}
		var ix *Index
		err := distrustOf(p)
		if err == nil {
			ix, err = bf.readIndex(p)
		}
		own := err == nil && ix.ownSpans
		if err == nil {
			err = bf.fits(ix)
		}
		if err != nil {
			if errors.Is(err, errCutShort) {
				bf.cutShort = err
			}
			if why := bf.reject(p, err); note == "" {
				note = why
			}
			continue
		}
		if note == "" && bf.cram != nil && ix.ownSpans && !own {
			note = "索引 " + p + " 中一部分切片的范围比其中的剪接比对短（samtools 由 MD 标签推出参考序列时的问题），已按比对本身改正，只在内存中；运行 depthtrace index " +
				shellQuote(bf.Path) + " 可更新索引文件"
		}
		bf.setIndex(ix, p, ix.Kind, note)
		return
	}
	bf.IdxNote = note
}
