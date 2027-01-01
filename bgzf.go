package main

import (
	"bytes"
	"compress/flate"
	"encoding/binary"
	"errors"
	"io"
	"slices"
	"sync"
	"time"
)

const (
	bgzfMaxBlock = 65536
	bgzfMaxData  = 0xff00 // payload per block when writing (same as htslib)
)

var (
	errNotBGZF = errors.New("不是 BGZF 压缩文件（BAM 必须是 BGZF 格式）")
	bgzfEOF    = []byte{0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0, 0, 0, 0, 0, 0, 0, 0}
)

// bgzfHeader parses the gzip member header of a BGZF block and returns the
// total block size and the header length (offset of the deflate data).
func bgzfHeader(h []byte) (bsize, hlen int, err error) {
	if len(h) < 12 {
		return 0, 0, io.ErrUnexpectedEOF
	}
	if h[0] != 31 || h[1] != 139 || h[2] != 8 || h[3]&4 == 0 {
		return 0, 0, errNotBGZF
	}
	xlen := int(binary.LittleEndian.Uint16(h[10:]))
	if len(h) < 12+xlen {
		return 0, 0, io.ErrUnexpectedEOF
	}
	for p := 12; p+4 <= 12+xlen; {
		slen := int(binary.LittleEndian.Uint16(h[p+2:]))
		if h[p] == 'B' && h[p+1] == 'C' && slen == 2 && p+6 <= 12+xlen {
			bsize = int(binary.LittleEndian.Uint16(h[p+4:])) + 1
			if bsize < 12+xlen+8 {
				return 0, 0, errNotBGZF
			}
			return bsize, 12 + xlen, nil
		}
		p += 4 + slen
	}
	return 0, 0, errNotBGZF
}

// inflateBlock decompresses a complete BGZF block and appends the payload to dst.
func (f *inflater) inflateBlock(blk []byte, hlen int, dst []byte, checkCRC bool) ([]byte, error) {
	bsize := len(blk)
	isize := int(binary.LittleEndian.Uint32(blk[bsize-4:]))
	if isize > bgzfMaxBlock {
		return dst, errCorrupt
	}
	start := len(dst)
	dst = slices.Grow(dst, isize)[:start+isize]
	if isize == 0 {
		return dst, nil
	}
	out := dst[start:]
	if err := f.inflate(blk[hlen:bsize-8], out); err != nil {
		return dst[:start], err
	}
	if checkCRC && checksum(out) != binary.LittleEndian.Uint32(blk[bsize-8:]) {
		return dst[:start], errCRC
	}
	return dst, nil
}

// blockReader returns consecutive BGZF blocks from an io.ReaderAt using a
// moving read window, so many small blocks cost few system calls.
type blockReader struct {
	ra     io.ReaderAt
	size   int64
	buf    []byte    // inSlack bytes longer than the data can be
	bufOff int64     // file offset of buf[0]
	bufN   int       // bytes read
	pos    int64     // file offset of the next block
	limit  int64     // read-ahead limit (file offset); <=0 means file size
	win    int       // bytes per read
	d      *dataFile // ra, if it is one
	look   lookAhead
	phys   int64 // profile: bytes read from the file
	tRead  int64 // profile: ns in ReadAt
}

func newBlockReader(ra io.ReaderAt, size int64, win int) *blockReader {
	r := &blockReader{size: size, win: win}
	r.source(ra)
	return r
}

func (r *blockReader) source(ra io.ReaderAt) {
	r.ra = ra
	r.d, _ = ra.(*dataFile)
}

func (r *blockReader) seek(off, limit int64) {
	r.pos = off
	r.limit = limit
}

// view returns the buffered bytes from file offset off on.
func (r *blockReader) view(off int64) []byte {
	if off < r.bufOff || off > r.bufOff+int64(r.bufN) {
		return nil
	}
	return r.buf[off-r.bufOff : r.bufN]
}

// ensure makes the buffer hold n bytes from r.pos on. It may move the data in
// the buffer: blocks returned by next are not valid any more.
func (r *blockReader) ensure(n int) error {
	tail := r.view(r.pos)
	if len(tail) >= n {
		return nil
	}
	if r.pos+int64(n) > r.size {
		return io.ErrUnexpectedEOF
	}
	have := len(tail)
	from := r.pos + int64(have)
	want := int64(r.win)
	if r.limit > 0 {
		want = min(want, r.limit-from)
	}
	want = max(want, int64(n-have), int64(bgzfMaxBlock-have))
	want = min(want, r.size-from)
	if need := have + int(want) + inSlack; len(r.buf) < need {
		// with room for what is carried over from one read to the next, up to
		// a batch of blocks, so that it need not grow again and again
		if r.buf != nil || want == int64(r.win) {
			need = max(need, min(2*need, r.win+useBatch*bgzfMaxBlock*3/4+inSlack))
		}
		nb := make([]byte, need)
		copy(nb, tail)
		r.buf = nb
	} else if have > 0 {
		copy(r.buf, tail)
	}
	r.bufOff, r.bufN = r.pos, have
	if r.d != nil && r.limit > 0 {
		r.look.at(r.d, from, want, min(r.limit, r.size))
	}
	var t0 time.Time
	if prof.on {
		t0 = time.Now()
	}
	m, err := r.ra.ReadAt(r.buf[have:have+int(want)], from)
	if prof.on {
		r.tRead += int64(time.Since(t0))
	}
	r.phys += int64(m)
	r.bufN += m
	if r.bufN < n {
		if err == nil || err == io.EOF {
			err = io.ErrUnexpectedEOF
		}
		r.bufN = 0
		return err
	}
	return nil
}

// ahead reads the next blocks, up to n, so that as many calls of next return
// blocks that stay valid together; it returns their number. It stops at the
// read-ahead limit, the end of the file, and at anything next will report.
func (r *blockReader) ahead(n int) int {
	p, k, more := r.pos, 0, true
	for k < n && p < r.size && (k == 0 || r.limit <= 0 || p < r.limit) {
		h := r.view(p)
		bsize, _, err := bgzfHeader(h)
		if err == nil && len(h) >= bsize {
			p += int64(bsize)
			k++
			continue
		}
		if err != nil && err != io.ErrUnexpectedEOF || !more {
			break
		}
		more = false // one read is enough
		if r.ensure(int(min(p-r.pos+bgzfMaxBlock, r.size-r.pos))) != nil {
			return 0
		}
	}
	return k
}

// next returns the next block (a view into the internal buffer, valid until
// the buffer has to be refilled), its file offset and header length.
func (r *blockReader) next() (coff int64, blk []byte, hlen int, err error) {
	if r.pos >= r.size {
		return r.pos, nil, 0, io.EOF
	}
	if err = r.ensure(18); err != nil {
		return r.pos, nil, 0, err
	}
	h := r.view(r.pos)
	bsize, hlen, err := bgzfHeader(h)
	if err == io.ErrUnexpectedEOF { // unusually long extra field
		if err = r.ensure(12 + int(binary.LittleEndian.Uint16(h[10:]))); err != nil {
			return r.pos, nil, 0, err
		}
		bsize, hlen, err = bgzfHeader(r.view(r.pos))
	}
	if err != nil {
		return r.pos, nil, 0, err
	}
	if err = r.ensure(bsize); err != nil {
		return r.pos, nil, 0, err
	}
	coff = r.pos
	blk = r.view(coff)[:bsize]
	r.pos += int64(bsize)
	return coff, blk, hlen, nil
}

// ---------------------------------------------------------------------------
// BGZF writer: compresses 64 KiB blocks in parallel and writes them in
// order. Output is readable by gzip/zcat and indexable by tabix.

// flateWriterPools keeps compressors per level (a reset writer keeps its level).
var (
	flateWriterPools [10]sync.Pool
	deflaterPool     = sync.Pool{New: func() any { return new(deflater) }}
)

// bgzfLevel is the DEFLATE level of BGZF outputs (-zlevel). Level 1 is the
// encoder of deflate.go, the others are those of compress/flate.
var bgzfLevel = 1

func compressBGZFBlock(data []byte, level int) []byte {
	level = min(max(level, 1), 9)
	if level == 1 {
		d := deflaterPool.Get().(*deflater)
		d.match(data)
		b := d.block(make([]byte, 0, len(data)/3+256), data)
		deflaterPool.Put(d)
		return b
	}
	var buf bytes.Buffer
	buf.Grow(len(data)/2 + 64)
	buf.Write([]byte{0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 'B', 'C', 0x02, 0, 0, 0})
	pool := &flateWriterPools[level]
	fw, _ := pool.Get().(*flate.Writer)
	if fw == nil {
		fw, _ = flate.NewWriter(&buf, level)
	} else {
		fw.Reset(&buf)
	}
	fw.Write(data)
	fw.Close()
	pool.Put(fw)
	var tail [8]byte
	binary.LittleEndian.PutUint32(tail[0:], checksum(data))
	binary.LittleEndian.PutUint32(tail[4:], uint32(len(data)))
	buf.Write(tail[:])
	b := buf.Bytes()
	binary.LittleEndian.PutUint16(b[16:], uint16(len(b)-1))
	return b
}

// appendBGZF appends data as BGZF blocks.
func appendBGZF(dst, data []byte, level int) []byte {
	for len(data) > 0 {
		n := min(len(data), bgzfMaxData)
		dst = append(dst, compressBGZFBlock(data[:n], level)...)
		data = data[n:]
	}
	return dst
}

type bgzfWriter struct {
	dst    io.Writer
	level  int
	cur    []byte
	queue  chan chan []byte
	done   chan error
	closed bool
	text   int64 // bytes of the blocks so far, uncompressed
}

func newBGZFWriter(dst io.Writer, threads int) *bgzfWriter {
	if threads < 1 {
		threads = 1
	}
	w := &bgzfWriter{dst: dst, level: bgzfLevel, queue: make(chan chan []byte, threads*4), done: make(chan error, 1)}
	w.cur = make([]byte, 0, bgzfMaxData)
	go func() {
		var err error
		for fut := range w.queue {
			b := <-fut
			if err == nil {
				_, err = dst.Write(b)
			}
		}
		if err == nil {
			_, err = dst.Write(bgzfEOF)
		}
		w.done <- err
	}()
	return w
}

func (w *bgzfWriter) Write(p []byte) (int, error) {
	n := len(p)
	for len(p) > 0 {
		room := bgzfMaxData - len(w.cur)
		if room > len(p) {
			room = len(p)
		}
		w.cur = append(w.cur, p[:room]...)
		p = p[room:]
		if len(w.cur) == bgzfMaxData {
			w.flushBlock()
		}
	}
	return n, nil
}

func (w *bgzfWriter) flushBlock() {
	if len(w.cur) == 0 {
		return
	}
	data := w.cur
	w.text += int64(len(data))
	w.cur = make([]byte, 0, bgzfMaxData)
	fut := make(chan []byte, 1)
	w.queue <- fut
	level := w.level
	go func() { fut <- compressBGZFBlock(data, level) }()
}

// writeBlocks writes complete BGZF blocks compressed by the caller.
func (w *bgzfWriter) writeBlocks(b []byte) {
	if len(b) == 0 {
		return
	}
	w.flushBlock()
	for p := 0; p < len(b); {
		size, _, err := bgzfHeader(b[p:])
		if err != nil {
			break
		}
		p += size
		w.text += int64(binary.LittleEndian.Uint32(b[p-4:]))
	}
	fut := make(chan []byte, 1)
	fut <- b
	w.queue <- fut
}

func (w *bgzfWriter) Close() error {
	if w.closed {
		return nil
	}
	w.closed = true
	w.flushBlock()
	close(w.queue)
	return <-w.done
}
