package main

import (
	"bytes"
	"compress/gzip"
	"context"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"sort"
	"strings"
	"sync"
	"sync/atomic"
)

type Chunk struct{ Beg, End uint64 }

type RefIndex struct {
	Bins     map[uint32][]Chunk
	Loff     map[uint32]uint64 // CSI only
	Lin      []uint64          // BAI linear index (16 kb windows)
	Mapped   uint64
	Unmapped uint64
	BegOff   uint64 // virtual offset of the first record (from the meta bin)
	EndOff   uint64
	HasMeta  bool
}

type Index struct {
	Kind     string // BAI or CSI
	MinShift uint
	Depth    uint
	Refs     []RefIndex
	NoCoor   uint64
}

func binFirst(l uint) int64 { return ((1 << (3 * l)) - 1) / 7 }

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

func forBins(beg, end int64, minShift, depth uint, fn func(uint32)) {
	end--
	s := minShift + depth*3
	t := int64(0)
	for l := uint(0); l <= depth; l++ {
		b, e := t+beg>>s, t+end>>s
		for i := b; i <= e; i++ {
			fn(uint32(i))
		}
		s -= 3
		t += 1 << (l * 3)
	}
}

func (ix *Index) metaBin() uint32 { return uint32(binFirst(ix.Depth+1) + 1) }

// LoadIndex reads a .bai or .csi file.
func LoadIndex(path string) (*Index, error) {
	raw, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	if len(raw) >= 2 && raw[0] == 0x1f && raw[1] == 0x8b { // CSI is BGZF-compressed
		zr, err := gzip.NewReader(bytes.NewReader(raw))
		if err != nil {
			return nil, err
		}
		raw, err = io.ReadAll(zr)
		if err != nil {
			return nil, err
		}
	}
	if len(raw) < 8 {
		return nil, errors.New("索引文件太短")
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
		if ix.MinShift < 1 || ix.MinShift > 30 || ix.Depth < 1 || ix.Depth > 12 {
			return nil, errors.New("CSI 参数异常")
		}
	default:
		return nil, errors.New("不是 BAI/CSI 索引文件")
	}
	nref := int(r.i32())
	if nref < 0 || nref > 50_000_000 {
		return nil, errors.New("索引中参考序列数量异常")
	}
	meta := ix.metaBin()
	ix.Refs = make([]RefIndex, nref)
	for i := 0; i < nref && r.err == nil; i++ {
		ri := &ix.Refs[i]
		nbin := int(r.i32())
		ri.Bins = make(map[uint32][]Chunk, nbin)
		if ix.Kind == "CSI" {
			ri.Loff = make(map[uint32]uint64, nbin)
		}
		for j := 0; j < nbin && r.err == nil; j++ {
			bin := r.u32()
			var loff uint64
			if ix.Kind == "CSI" {
				loff = r.u64()
			}
			nch := int(r.i32())
			if nch < 0 || nch > len(r.b)/16 {
				return nil, errors.New("索引 chunk 数异常")
			}
			if bin == meta {
				for k := 0; k < nch; k++ {
					a, b := r.u64(), r.u64()
					if k == 0 {
						ri.BegOff, ri.EndOff = a, b
					} else if k == 1 {
						ri.Mapped, ri.Unmapped = a, b
					}
				}
				ri.HasMeta = true
				continue
			}
			ch := make([]Chunk, nch)
			for k := range ch {
				ch[k].Beg, ch[k].End = r.u64(), r.u64()
			}
			ri.Bins[bin] = ch
			if ix.Kind == "CSI" {
				ri.Loff[bin] = loff
			}
		}
		if ix.Kind == "BAI" {
			nint := int(r.i32())
			if nint < 0 || nint > len(r.b)/8 {
				return nil, errors.New("线性索引长度异常")
			}
			ri.Lin = make([]uint64, nint)
			for k := range ri.Lin {
				ri.Lin[k] = r.u64()
			}
		}
	}
	if r.err != nil {
		return nil, errors.New("索引文件被截断")
	}
	if len(r.b)-r.p >= 8 {
		ix.NoCoor = r.u64()
	}
	return ix, nil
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
	if ix.Kind == "BAI" {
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
		if lo, ok := ri.Loff[bin]; ok {
			return lo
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
	forBins(beg, end, ix.MinShift, ix.Depth, func(bin uint32) {
		for _, c := range ri.Bins[bin] {
			if c.End > minOff {
				if c.Beg < minOff {
					c.Beg = minOff
				}
				out = append(out, c)
			}
		}
	})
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
	ri := &b.refs[b.curTid]
	if b.haveSave {
		ri.Bins[b.saveBin] = append(ri.Bins[b.saveBin], Chunk{b.saveOff, b.lastOff})
	}
	ri.EndOff = b.lastOff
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
		ri.Bins = map[uint32][]Chunk{}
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
			ri.Bins[b.saveBin] = append(ri.Bins[b.saveBin], Chunk{b.saveOff, beg})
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
		for bin, ch := range ri.Bins {
			m := ch[:1]
			for _, c := range ch[1:] {
				if c.Beg>>16 == m[len(m)-1].End>>16 {
					m[len(m)-1].End = c.End
				} else {
					m = append(m, c)
				}
			}
			ri.Bins[bin] = m
		}
		if kind == "BAI" {
			ri.Lin = lin
		} else {
			ri.Loff = make(map[uint32]uint64, len(ri.Bins))
			for bin := range ri.Bins {
				// first bottom-level window covered by the bin
				l := uint(0)
				for x := int64(bin); x > 0; x = (x - 1) >> 3 {
					l++
				}
				bot := (int64(bin) - binFirst(l)) << (3 * (b.depth - l))
				if bot < int64(len(lin)) {
					ri.Loff[bin] = lin[bot]
				} else {
					ri.Loff[bin] = 0
				}
			}
		}
	}
	return ix
}

// BuildIndex scans the whole BAM once and builds an index in memory.
func (bf *BamFile) BuildIndex(ctx context.Context, threads int, prog *Progress) (*Index, error) {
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
	b := &idxBuilder{minShift: minShift, depth: depth, refs: make([]RefIndex, len(bf.Refs)),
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
		if err := b.push(tid, pos, rend, le16(rec[14:])&fUnmapped != 0, beg, end); err != nil {
			perr = err
			return false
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
	for at < bf.Size {
		c := scanChunkPool.Get().(*scanChunk)
		c.refs.Store(1)
		n := copy(c.buf, rest)
		want := min(int64(scanChunkSize), bf.Size-at-int64(n))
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
			for p < n && len(bt.blks) < maxBatch {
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

// WriteIndex writes the index in its own format (BAI raw, CSI BGZF-compressed).
func (ix *Index) WriteIndex(path string) error {
	var buf bytes.Buffer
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
		bins := make([]uint32, 0, len(ri.Bins))
		for b := range ri.Bins {
			bins = append(bins, b)
		}
		sort.Slice(bins, func(i, j int) bool { return bins[i] < bins[j] })
		n := len(bins)
		if ri.HasMeta {
			n++
		}
		w(int32(n))
		for _, b := range bins {
			w(b)
			if ix.Kind == "CSI" {
				w(ri.Loff[b])
			}
			w(int32(len(ri.Bins[b])))
			for _, c := range ri.Bins[b] {
				w(c.Beg)
				w(c.End)
			}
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
	tmp := path + ".tmp"
	f, err := os.Create(tmp)
	if err != nil {
		return err
	}
	if ix.Kind == "CSI" {
		bw := newBGZFWriter(f, 4)
		bw.Write(buf.Bytes())
		err = bw.Close()
	} else {
		_, err = f.Write(buf.Bytes())
	}
	if cerr := f.Close(); err == nil {
		err = cerr
	}
	if err != nil {
		os.Remove(tmp)
		return err
	}
	return os.Rename(tmp, path)
}

// indexCandidates lists possible index paths for a BAM file.
func indexCandidates(bam string) []string {
	base := strings.TrimSuffix(bam, ".bam")
	return []string{bam + ".csi", bam + ".bai", base + ".csi", base + ".bai"}
}

func (bf *BamFile) loadIndex() {
	var firstErr error
	var maxLen int64
	for _, r := range bf.Refs {
		maxLen = max(maxLen, r.Len)
	}
	for _, p := range indexCandidates(bf.Path) {
		if p == bf.Path {
			continue
		}
		st, err := os.Stat(p)
		if err != nil {
			continue
		}
		ix, err := LoadIndex(p)
		if err != nil {
			if firstErr == nil {
				firstErr = fmt.Errorf("%s: %v", p, err)
			}
			continue
		}
		if len(ix.Refs) != len(bf.Refs) {
			if firstErr == nil {
				firstErr = fmt.Errorf("%s 与 BAM 的参考序列数量不一致，可能不是该 BAM 的索引", p)
			}
			continue
		}
		if ix.Kind == "BAI" && maxLen > 1<<29 {
			if firstErr == nil {
				firstErr = fmt.Errorf("%s 是 BAI，但存在长度 > 512 Mb 的染色体，需要 CSI 索引", p)
			}
			continue
		}
		note := ""
		if st.ModTime().Before(bf.ModTime) {
			note = "索引文件比 BAM 旧，可能已过期"
		}
		bf.setIndex(ix, p, ix.Kind, note)
		return
	}
	if firstErr != nil {
		bf.IdxNote = firstErr.Error()
	}
}
