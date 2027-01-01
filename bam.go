package main

import (
	"bytes"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"sort"
	"strings"
	"sync"
	"sync/atomic"
	"time"
)

// CIGAR operation codes.
const (
	cMatch   = 0
	cIns     = 1
	cDel     = 2
	cRefSkip = 3
	cSoft    = 4
	cHard    = 5
	cPad     = 6
	cEqual   = 7
	cDiff    = 8
)

// SAM flags.
const (
	fPaired    = 0x1
	fUnmapped  = 0x4
	fMateUnmap = 0x8
	fReverse   = 0x10
	fMateRev   = 0x20
	fRead1     = 0x40
	fRead2     = 0x80
	fSecondary = 0x100
	fQCFail    = 0x200
	fDup       = 0x400
	fSupp      = 0x800
)

type Ref struct {
	Name     string `json:"name"`
	Len      int64  `json:"len"`
	Mapped   uint64 `json:"mapped"`
	Unmapped uint64 `json:"unmapped"`
	Data     bool   `json:"data,omitempty"` // the index has alignments (a CRAM index does not count them)
}

var fileIDs atomic.Uint64

type BamFile struct {
	ID         uint64 // process-unique, keys the block cache
	Path       string
	Name       string
	Sample     string
	Size       int64
	ModTime    time.Time
	Refs       []Ref
	refByName  map[string]int
	Header     string
	SortOrder  string
	FirstVoff  uint64
	ReadLen    int  // mean read length of the first reads
	SpanP99    int  // 99th percentile of reference span of the first reads
	ReadGroups int  // @RG lines in the header
	MultiRG    bool // several read groups: mates are matched within a read group

	f       *dataFile
	cram    *cramFile // a CRAM file; nil: BAM
	mu      sync.RWMutex
	idx     *Index
	IdxPath string
	IdxKind string // "BAI", "CSI", "CRAI", "" (none)
	IdxNote string // why an index file was not used, or what to know about it
	Warn    string // the file looks incomplete
	// an index file knows of data behind the end of the file
	cutShort error
	rejected []rejectedIndex // index files that were not used
	checked  string          // "full": the index in use has been compared with the whole file
	renewing sync.Mutex      // the viewer replaces the index
	find     *finder         // for idx
}

// rejectedIndex is an index file that does not fit its data file.
type rejectedIndex struct {
	Path   string `json:"path"`
	Reason string `json:"reason"`
}

func le16(b []byte) uint16 { return binary.LittleEndian.Uint16(b) }
func le32(b []byte) uint32 { return binary.LittleEndian.Uint32(b) }
func le64(b []byte) uint64 { return binary.LittleEndian.Uint64(b) }

// OpenBam opens a BAM or CRAM file, parses its header and loads the index if
// present.
func OpenBam(path string) (*BamFile, error) {
	path = filepath.Clean(path)
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	st, err := f.Stat()
	if err != nil {
		f.Close()
		return nil, err
	}
	if st.IsDir() {
		f.Close()
		return nil, fmt.Errorf("%s 是目录", path)
	}
	bf := &BamFile{ID: fileIDs.Add(1), Path: path, Name: filepath.Base(path), Size: st.Size(), ModTime: st.ModTime(), f: newDataFile(f)}
	if isCram(f) {
		if err := bf.openCram(); err != nil {
			f.Close()
			return nil, fmt.Errorf("读取 CRAM 头失败: %w", err)
		}
		if err := openInputRef(); err != nil {
			f.Close()
			return nil, err
		}
	} else if err := bf.readHeader(); err != nil {
		f.Close()
		if errors.Is(err, errNotBGZF) && strings.HasSuffix(strings.ToLower(path), ".sam") {
			return nil, errors.New("SAM 文本格式请先转换：samtools sort -o x.bam x.sam && samtools index x.bam")
		}
		return nil, fmt.Errorf("读取 BAM 头失败: %w", err)
	}
	bf.headerFields()
	if len(bf.Refs) == 0 {
		f.Close()
		return nil, fmt.Errorf("%s 头中没有参考序列（@SQ），像是还没有比对的数据（uBAM）；请先比对到参考基因组", bf.format())
	}
	if !bf.hasEOF() {
		bf.Warn = bf.Name + " 末尾没有结束标记，文件可能不完整（例如没有下载或复制完）"
	}
	sampled := make(chan struct{})
	go func() {
		bf.sampleReads()
		close(sampled)
	}()
	bf.loadIndex()
	<-sampled
	return bf, nil
}

func (bf *BamFile) Close() {
	bf.f.Close()
	if bf.cram != nil {
		cramSliceCache.drop(bf.ID)
	}
}

// hasEOF looks for the mark at the end of a complete file: an empty BGZF
// block, or a container with the letters EOF as its position. Files written
// by very old programs do not have it.
func (bf *BamFile) hasEOF() bool {
	n := min(bf.Size, 40)
	b := make([]byte, n)
	if _, err := bf.f.ReadAt(b, bf.Size-n); err != nil && err != io.EOF {
		return true
	}
	if bf.cram != nil {
		return bf.cram.major == 2 && bf.cram.minor == 0 || bytes.Contains(b, []byte{0xe0, 'E', 'O', 'F'})
	}
	return bytes.HasSuffix(b, bgzfEOF)
}

// cramVersion is "CRAM 3.1" or the like, or empty for a BAM file.
func (bf *BamFile) cramVersion() string {
	if bf.cram == nil {
		return ""
	}
	return fmt.Sprintf("CRAM %d.%d", bf.cram.major, bf.cram.minor)
}

// format names the file format.
func (bf *BamFile) format() string {
	if bf.cram != nil {
		return "CRAM"
	}
	return "BAM"
}

func (bf *BamFile) index() *Index {
	bf.mu.RLock()
	defer bf.mu.RUnlock()
	return bf.idx
}

func (bf *BamFile) setIndex(ix *Index, path, kind, note string) {
	bf.mu.Lock()
	bf.idx, bf.IdxPath, bf.IdxKind, bf.IdxNote = ix, path, kind, note
	bf.find = &finder{bf: bf, ix: ix}
	if ix != nil {
		for i := range bf.Refs {
			if i < len(ix.Refs) {
				bf.Refs[i].Mapped = ix.Refs[i].Mapped
				bf.Refs[i].Unmapped = ix.Refs[i].Unmapped
				bf.Refs[i].Data = len(ix.Refs[i].Bins) > 0 || len(ix.Refs[i].slices) > 0
			}
		}
	}
	bf.mu.Unlock()
}

func (bf *BamFile) readHeader() error {
	br := newBlockReader(bf.f, bf.Size, 128<<10)
	br.seek(0, 0)
	var z inflater
	var ubuf []byte
	type bm struct {
		coff   int64
		ustart int
	}
	var blocks []bm
	need := func(n int) error {
		for len(ubuf) < n {
			coff, blk, hlen, err := br.next()
			if err != nil {
				if err == io.EOF {
					return io.ErrUnexpectedEOF
				}
				return err
			}
			blocks = append(blocks, bm{coff, len(ubuf)})
			if ubuf, err = z.inflateBlock(blk, hlen, ubuf, true); err != nil {
				return err
			}
		}
		return nil
	}
	if err := need(8); err != nil {
		return err
	}
	if string(ubuf[:4]) != "BAM\x01" {
		return errors.New("文件头不是 BAM 魔数 (BAM\\1)")
	}
	ltext := int(int32(le32(ubuf[4:])))
	if ltext < 0 || ltext > 1<<30 {
		return errors.New("BAM 头长度异常")
	}
	if err := need(12 + ltext); err != nil {
		return err
	}
	bf.Header = strings.TrimRight(string(ubuf[8:8+ltext]), "\x00")
	nref := int(int32(le32(ubuf[8+ltext:])))
	if nref < 0 || nref > 50_000_000 {
		return errors.New("参考序列数量异常")
	}
	p := 12 + ltext
	bf.Refs = make([]Ref, nref)
	bf.refByName = make(map[string]int, nref)
	for i := 0; i < nref; i++ {
		if err := need(p + 4); err != nil {
			return err
		}
		ln := int(int32(le32(ubuf[p:])))
		if ln < 1 || ln > 1<<20 {
			return errors.New("参考序列名长度异常")
		}
		if err := need(p + 8 + ln); err != nil {
			return err
		}
		name := string(ubuf[p+4 : p+4+ln-1])
		bf.Refs[i] = Ref{Name: name, Len: int64(int32(le32(ubuf[p+4+ln:])))}
		bf.refByName[name] = i
		p += 8 + ln
	}
	for j := len(blocks) - 1; j >= 0; j-- {
		if blocks[j].ustart <= p {
			bf.FirstVoff = uint64(blocks[j].coff)<<16 | uint64(p-blocks[j].ustart)
			break
		}
	}
	return nil
}

// headerFields takes the sort order, sample and read groups from the header.
func (bf *BamFile) headerFields() {
	for _, line := range strings.Split(bf.Header, "\n") {
		fields := strings.Split(strings.TrimRight(line, "\r"), "\t")
		switch fields[0] {
		case "@HD":
			for _, fl := range fields[1:] {
				if strings.HasPrefix(fl, "SO:") {
					bf.SortOrder = fl[3:]
				}
			}
		case "@RG":
			bf.ReadGroups++
			for _, fl := range fields[1:] {
				if strings.HasPrefix(fl, "SM:") && bf.Sample == "" {
					bf.Sample = fl[3:]
				}
			}
		}
	}
	bf.MultiRG = bf.ReadGroups > 1
}

// RefID resolves a reference name, also trying with/without a "chr" prefix.
func (bf *BamFile) RefID(name string) (int, bool) {
	if i, ok := bf.refByName[name]; ok {
		return i, true
	}
	if strings.HasPrefix(name, "chr") {
		if i, ok := bf.refByName[name[3:]]; ok {
			return i, true
		}
	} else if i, ok := bf.refByName["chr"+name]; ok {
		return i, true
	}
	switch strings.ToLower(name) {
	case "mt", "chrm", "m":
		for _, alt := range []string{"chrM", "MT", "M", "chrMT"} {
			if i, ok := bf.refByName[alt]; ok {
				return i, true
			}
		}
	}
	lname := strings.ToLower(name)
	for i, r := range bf.Refs {
		if strings.ToLower(r.Name) == lname {
			return i, true
		}
	}
	return -1, false
}

// recordCigar returns the raw CIGAR (4 bytes per op) of a record. Records
// with more than 65535 operations store "<lseq>S<reflen>N" in the CIGAR
// field and the real CIGAR in the CG:B:I tag.
func recordCigar(rec []byte) ([]byte, bool) {
	lname := int(rec[8])
	ncig := int(le16(rec[12:]))
	lseq := int(int32(le32(rec[16:])))
	co := 32 + lname
	ce := co + 4*ncig
	if ce > len(rec) || lseq < 0 {
		return nil, false
	}
	cig := rec[co:ce]
	if ncig == 2 {
		c0, c1 := le32(cig), le32(cig[4:])
		if c0&15 == cSoft && int(c0>>4) == lseq && c1&15 == cRefSkip {
			aux := ce + (lseq+1)/2 + lseq
			if aux <= len(rec) {
				if cg, ok := findCGTag(rec[aux:]); ok {
					return cg, true
				}
			}
		}
	}
	return cig, true
}

func findCGTag(a []byte) ([]byte, bool) {
	for len(a) >= 3 {
		t0, t1, typ := a[0], a[1], a[2]
		a = a[3:]
		sz := 0
		switch typ {
		case 'A', 'c', 'C':
			sz = 1
		case 's', 'S':
			sz = 2
		case 'i', 'I', 'f':
			sz = 4
		case 'Z', 'H':
			i := bytes.IndexByte(a, 0)
			if i < 0 {
				return nil, false
			}
			sz = i + 1
		case 'B':
			if len(a) < 5 {
				return nil, false
			}
			sub := a[0]
			cnt := int(le32(a[1:]))
			esz := 0
			switch sub {
			case 'c', 'C':
				esz = 1
			case 's', 'S':
				esz = 2
			case 'i', 'I', 'f':
				esz = 4
			default:
				return nil, false
			}
			if cnt < 0 || 5+cnt*esz > len(a) {
				return nil, false
			}
			if t0 == 'C' && t1 == 'G' && sub == 'I' {
				return a[5 : 5+cnt*4], true
			}
			sz = 5 + cnt*esz
		default:
			return nil, false
		}
		if sz > len(a) {
			return nil, false
		}
		a = a[sz:]
	}
	return nil, false
}

// cigarReadLen returns the number of read bases a CIGAR accounts for.
func cigarReadLen(cig []byte) (l int64) {
	for i := 0; i+4 <= len(cig); i += 4 {
		c := le32(cig[i:])
		switch c & 15 {
		case cMatch, cIns, cSoft, cEqual, cDiff:
			l += int64(c >> 4)
		}
	}
	return l
}

func cigarRefLen(cig []byte) int64 {
	var l int64
	for i := 0; i+4 <= len(cig); i += 4 {
		c := le32(cig[i:])
		switch c & 15 {
		case cMatch, cDel, cRefSkip, cEqual, cDiff:
			l += int64(c >> 4)
		}
	}
	return l
}

// recordEnd returns the end coordinate (exclusive) used for indexing.
func recordEnd(rec []byte, pos int64) int64 {
	if le16(rec[14:])&fUnmapped == 0 {
		if cig, ok := recordCigar(rec); ok {
			if l := cigarRefLen(cig); l > 0 {
				return pos + l
			}
		}
	}
	return pos + 1
}

// sampleReads estimates read length and reference span from the first reads;
// long-read data gets larger parallel task sizes.
func (bf *BamFile) sampleReads() {
	var lens, spans []int
	rr := newRecordReader(bf.f, bf.Size)
	if bf.cram != nil {
		rr.file, rr.need = bf, 0
	}
	_ = rr.scan(bf.FirstVoff, ^uint64(0), func(rec []byte, voff uint64) bool {
		flag := le16(rec[14:])
		if flag&(fUnmapped|fSecondary|fSupp) == 0 && int32(le32(rec[0:])) >= 0 {
			if cig, ok := recordCigar(rec); ok {
				n := int(int32(le32(rec[16:])))
				if bf.cram != nil { // decoded without the bases
					n = int(cigarReadLen(cig))
				}
				lens = append(lens, n)
				spans = append(spans, int(cigarRefLen(cig)))
			}
		}
		return len(lens) < 2000 && rr.bytesRead < 8<<20
	})
	if len(lens) == 0 {
		bf.ReadLen, bf.SpanP99 = 150, 300
		return
	}
	s := 0
	for _, l := range lens {
		s += l
	}
	bf.ReadLen = s / len(lens)
	sort.Ints(spans)
	bf.SpanP99 = spans[len(spans)*99/100]
}

// maxBatch (inflate_*.go) is the number of blocks decompressed at a time:
// enough to keep the lanes of the decoder busy, few enough for them to stay in
// the L2 cache.
const longRecord = 1 << 20 // records larger than this do not move for every batch

const readWindow = 512 << 10 // bytes per file read

// recordReader iterates over BAM records between two virtual offsets.
type recordReader struct {
	br        *blockReader
	z         inflater
	mem       []byte // see batches
	base      int    // where the blocks begin in mem
	nb        int    // number of blocks in mem
	pendVoff  uint64 // virtual offset of a record that begins before base
	blks      [maxBatch]readBlock
	jobs      [maxBatch]infJob
	crc       bool
	bytesRead int64 // compressed bytes of the blocks that fn has seen records of
	file      *BamFile
	near      int64        // from this file offset on, the caller is likely to stop soon
	blocks    int64        // profile: blocks decompressed
	hits      int64        // profile: blocks taken from the block cache
	comp      int64        // profile: compressed bytes of the blocks decompressed
	uncomp    int64        // profile: bytes produced
	tInflate  int64        // profile: ns decompressing
	share     []cacheRange // compressed offsets shared with neighbouring tasks
	track     bool         // a worker's reader (profiled)
	bulk      bool         // more than the block cache can hold: share only

	need  cramNeed       // CRAM: what the caller looks at
	slice *cramSliceData // CRAM: memory of the last slice
	next  cramNext       // CRAM: the slice after it, if read already
	addr  int64          // CRAM: of the slice that is parsed
	lines *craiLines     // CRAM: of the index, to be compared with the slices

	edge  edge // see proof.go
	probe *prober
}

// readBlock is a decompressed block in recordReader.mem.
type readBlock struct {
	coff, csize int64
	start, end  int
	job         int  // index in jobs, or -1: from the block cache
	cache       bool // put it into the block cache
}

// The block cache (cache.go) is set per command: the viewer, plots and
// compare cache every block they decompress; depth only the blocks around
// task boundaries, which two tasks decompress.
var (
	blkCache *blockCache
	cacheAll bool
)

func (r *recordReader) useCache(off int64) bool {
	if blkCache == nil || r.file == nil {
		return false
	}
	if cacheAll && !r.bulk {
		return true
	}
	for _, c := range r.share {
		if off >= c.lo && off < c.hi {
			return true
		}
	}
	return false
}

func newRecordReader(ra io.ReaderAt, size int64) *recordReader {
	return &recordReader{br: newBlockReader(ra, size, readWindow), crc: true, need: cnAll}
}

// scan calls fn for every record whose start virtual offset is in
// [beg, end). fn receives the record without its 4-byte length prefix and
// returns false to stop. Records spanning block boundaries are handled.
func (r *recordReader) scan(beg, end uint64, fn func(rec []byte, voff uint64) bool) error {
	if r.file != nil && r.file.cram != nil {
		return r.scanCram(beg, end, fn)
	}
	return r.batches(beg, end, func(mem []byte, p, n, stop int) (int, bool, error) {
		cur, curEnd := 0, r.blks[0].end // the block p is in
		seen, seenEnd := 0, r.base      // blocks counted in bytesRead
		for {
			for p >= curEnd && cur+1 < r.nb {
				cur++
				curEnd = r.blks[cur].end
			}
			if p >= stop {
				return p, false, nil
			}
			q, err := recordAt(mem, p, n)
			if q == 0 {
				return p, true, err
			}
			for q > seenEnd {
				r.bytesRead += r.blks[seen].csize
				seenEnd = r.blks[seen].end
				seen++
			}
			voff := r.pendVoff
			if p >= r.base {
				voff = uint64(r.blks[cur].coff)<<16 | uint64(p-r.blks[cur].start)
			}
			if !fn(mem[p+4:q:q], voff) {
				return p, false, nil
			}
			p = q
		}
	})
}

// recordAt returns the end of the record at mem[p:n], or 0 if it is not
// complete.
func recordAt(mem []byte, p, n int) (int, error) {
	if p+4 > n {
		return 0, nil
	}
	bs := int(int32(le32(mem[p:])))
	if bs < 32 || bs > 1<<30 {
		return 0, fmt.Errorf("BAM 记录长度异常 (%d)", bs)
	}
	if p+4+bs > n {
		return 0, nil
	}
	return p + 4 + bs, nil
}

// batches decompresses the blocks from virtual offset beg on and calls parse
// with the records found so far: those complete in mem[p:n] and starting
// before stop are to be used. parse returns the position of the first record
// not used, and false to end the scan.
//
// Blocks are decompressed several at a time, one after the other into mem:
//
//	| >= 32 KiB: end of an incomplete record | block | block | ... |
//	                                         ^ base
//
// A record that is not complete at the end of a batch is moved to the place
// right before the next one; a very long one stays, and the next batch goes
// behind the last, as long as there is room.
func (r *recordReader) batches(beg, end uint64, parse func(mem []byte, p, n, stop int) (int, bool, error)) error {
	if r.file != nil && r.file.cram != nil {
		return r.batchesCram(beg, end, parse)
	}
	uoff := int(beg & 0xffff)
	endC, endU := int64(end>>16), int(end&0xffff)
	toEOF := end == ^uint64(0)
	limit := endC + bgzfMaxBlock
	if toEOF {
		limit = 0
	}
	past := func(off int64) bool { return !toEOF && (off > endC || off == endC && endU == 0) }
	r.br.seek(int64(beg>>16), limit)
	p, n := 0, 0 // data not used yet: mem[p:n]
	var pendErr error
	r.nb, r.base = 0, 0
	for batch := useLanes; ; batch = min(2*batch, useBatch) {
		// What is left is an incomplete record. Without one, stop at the end.
		carry := n - p
		first := r.nb == 0
		if !first && carry == 0 && past(r.br.pos) {
			return nil
		}
		if pendErr != nil {
			return pendErr
		}
		if carry > 0 && p >= r.base {
			r.pendVoff = r.voffset(p)
		}
		if r.near > 0 && r.br.pos >= r.near {
			batch = useLanes
		}
		if room := batch * bgzfMaxBlock; carry > longRecord && len(r.mem)-n >= room {
			r.base = n
		} else {
			base := max(window, carry)
			mem := r.mem
			if need := base + room; len(mem) < need {
				if carry > window { // long records: the next may be longer
					need += carry
				}
				mem = make([]byte, need)
			}
			if carry > 0 {
				copy(mem[base-carry:base], r.mem[p:n])
			}
			r.mem, r.base = mem, base
			p, n = base-carry, base
		}
		mem, base := r.mem, r.base

		// the next batch
		var err error
		nb, nj, inBuf := 0, 0, 0
		for nb < batch {
			b := &r.blks[nb]
			off := r.br.pos
			if nb > 0 && past(off) {
				break
			}
			*b = readBlock{coff: off, start: n, job: -1, cache: r.useCache(off)}
			if b.cache {
				if m, csize, ok := blkCache.appendBlock(mem[:n], r.file.ID, off); ok {
					n = len(m)
					b.cache = false
					b.csize, b.end = csize, n
					r.br.pos += csize
					r.hits++
					inBuf--
					nb++
					continue
				}
			}
			if nj == 0 {
				inBuf = r.br.ahead(batch - nb)
			} else if inBuf <= 0 {
				break
			}
			var blk []byte
			var hlen int
			if _, blk, hlen, err = r.br.next(); err != nil {
				break
			}
			inBuf--
			foot := blk[len(blk)-8:]
			isize := int(le32(foot[4:]))
			if isize > bgzfMaxBlock {
				err = fmt.Errorf("解压 BGZF 块 @%d 失败: %w", off, errCorrupt)
				break
			}
			b.csize, b.end, b.job = int64(len(blk)), n+isize, nj
			r.jobs[nj] = infJob{in: blk[hlen : len(blk)-8], out: mem[n : n+isize], crc: le32(foot), check: r.crc}
			n += isize
			nj++
			nb++
		}
		if err == io.EOF {
			if nb == 0 {
				return nil
			}
			err = nil // found again by the next round
		}
		pendErr = err
		if nj > 0 {
			if ok := r.inflateBatch(nb, nj, &pendErr); ok < nb {
				nb = ok
				n = r.blks[nb].start
			}
		}
		if nb == 0 {
			return pendErr
		}
		r.nb = nb
		stop := int(^uint(0) >> 1) // where virtual offset end is in mem
		if !toEOF {
			for i := range r.blks[:nb] {
				if b := &r.blks[i]; b.coff > endC {
					stop = b.start
					break
				} else if b.coff == endC {
					stop = b.start + endU
					break
				}
			}
		}
		if first {
			if uoff > r.blks[0].end-r.blks[0].start {
				return fmt.Errorf("%w（虚拟偏移超出块范围 @%d）", errNoRecord, r.blks[0].coff)
			}
			p = base + uoff
			if r.edge.on {
				if err := r.edge.begin(r, mem, base, p, n); err != nil {
					return err
				}
			}
		}
		var more bool
		if p, more, err = parse(mem, p, n, stop); err != nil {
			return fmt.Errorf("%w @ voffset %d", err, r.voffset(p))
		}
		if !more || p >= stop {
			if r.edge.on {
				r.edge.end(r, mem, p, n)
			}
			return nil
		}
	}
}

// voffset returns the virtual offset of position p in mem, for CRAM files that
// of its slice.
func (r *recordReader) voffset(p int) uint64 {
	if r.file != nil && r.file.cram != nil {
		return cramVoff(r.addr, 0)
	}
	if p < r.base {
		return r.pendVoff
	}
	i := 0
	for i+1 < r.nb && p >= r.blks[i].end {
		i++
	}
	return uint64(r.blks[i].coff)<<16 | uint64(p-r.blks[i].start)
}

// inflateBatch decompresses the nj jobs of the nb blocks in mem. It returns
// the number of blocks before the first that failed.
func (r *recordReader) inflateBatch(nb, nj int, failed *error) int {
	var t0 time.Time
	if prof.on {
		t0 = time.Now()
	}
	r.z.decode(r.jobs[:nj])
	if prof.on {
		r.tInflate += int64(time.Since(t0))
	}
	for i := range r.blks[:nb] {
		b := &r.blks[i]
		if b.job < 0 {
			continue
		}
		if err := r.jobs[b.job].err; err != nil {
			*failed = fmt.Errorf("解压 BGZF 块 @%d 失败: %w", b.coff, err)
			return i
		}
		r.blocks++
		r.comp += b.csize
		r.uncomp += int64(b.end - b.start)
		if r.track && prof.on {
			prof.noteBlock(r.file, b.coff)
		}
		if b.cache {
			blkCache.put(r.file.ID, b.coff, b.csize, r.jobs[b.job].out)
		}
	}
	return nb
}
