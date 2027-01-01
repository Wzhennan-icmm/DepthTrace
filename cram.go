package main

// CRAM 2.x and 3.x input (hts-specs, CRAMv3). A slice is decoded into BAM
// records, so that everything behind recordReader works on both formats. What
// a caller does not need (names, qualities, sequences, tags) is neither
// decompressed nor decoded, and the reference sequence is only read when the
// bases or a missing NM tag are asked for.

import (
	"bytes"
	"crypto/md5"
	"encoding/binary"
	"encoding/hex"
	"errors"
	"flag"
	"fmt"
	"hash/crc32"
	"io"
	"math"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strconv"
	"strings"
	"sync"
	"sync/atomic"
	"time"
)

// cramNeed tells which parts of the records are needed. Flags, positions,
// CIGAR and MAPQ are always decoded.
type cramNeed uint16

const (
	cnName cramNeed = 1 << iota // QNAME
	cnMate                      // RNEXT, PNEXT
	cnRG                        // the read group
	cnTags                      // the tags the rules use, see cramRuleTag
	cnNM                        // NM even if it has to be computed from the reference
	cnQual                      // QUAL
	cnSeq                       // SEQ
	cnRest                      // TLEN, all tags, MD and NM as samtools restores them
	cnPair                      // QNAME of records whose mate may cover the same positions; others are called *
	cnAll  cramNeed = 1<<iota - 1
)

// cramNeed returns what a filter looks at.
func (f *Filter) cramNeed() (n cramNeed) {
	if f.NoOverlap {
		n |= cnPair | cnMate | cnRG
	}
	if f.Unique || f.MinIdent > 0 {
		n |= cnTags
	}
	if f.MinIdent > 0 {
		n |= cnNM
	}
	if f.MinBaseQ > 0 {
		n |= cnQual
	}
	return n
}

func cramRuleTag(a, b byte) bool {
	switch uint16(a)<<8 | uint16(b) {
	case 'N'<<8 | 'H', 'N'<<8 | 'M', 'A'<<8 | 'S', 'X'<<8 | 'S', 'X'<<8 | '0', 'X'<<8 | 'T', 'd'<<8 | 'e', 'R'<<8 | 'G', 'c'<<8 | 'F':
		return true
	}
	return false
}

// tag tells whether a tag is needed.
func (n cramNeed) tag(a, b byte) bool {
	return n&cnRest != 0 || n&cnTags != 0 && cramRuleTag(a, b) || n&cnRG != 0 && a == 'R' && b == 'G'
}

// cramFile is what a BamFile has in addition if it is a CRAM file.
type cramFile struct {
	bf           *BamFile
	major, minor int
	first        int64    // offset of the first container with data
	rg           []string // read group IDs in the order of the header
	unknownRG    int      // index of a last group "UNKNOWN" (old Java writers), or -1
	prefix       string   // for generated read names

	mu     sync.Mutex
	conts  map[int64]*cramCont // containers read last
	order  []int64
	slices []cramSlice // all slices in file order; nil before there is an index
	ref    *cramRef

	ownSpans atomic.Bool // the index does not rely on the slice headers, see shortSpans
}

// cramCont is a container header with its compression header.
type cramCont struct {
	off, data, next  int64 // file offsets: container, its first block, the container behind
	tid, start, span int32
	nrec             int32
	counter          int64
	marks            []int32
	comp             *cramComp
	once             sync.Once
	err              error
}

// cramSlice is a slice of the file. Its virtual address, container offset
// plus offset in the container, orders slices as the file does.
type cramSlice struct {
	cont int64
	rel  int32
	size int32
}

func (s cramSlice) addr() int64 { return s.cont + int64(s.rel) }

// cramVoff is the virtual offset of record i of the slice at addr.
func cramVoff(addr int64, i int) uint64 {
	return uint64(addr+int64(i>>16))<<16 | uint64(i&0xffff)
}

const cramMagic = "CRAM"

// isCram tells whether the file starts like a CRAM file.
func isCram(f io.ReaderAt) bool {
	var b [4]byte
	_, err := f.ReadAt(b[:], 0)
	return err == nil && string(b[:]) == cramMagic
}

// openCram reads the file definition and the SAM header.
func (bf *BamFile) openCram() error {
	var d [26]byte
	if _, err := bf.f.ReadAt(d[:], 0); err != nil {
		return io.ErrUnexpectedEOF
	}
	c := &cramFile{bf: bf, major: int(d[4]), minor: int(d[5]), unknownRG: -1, prefix: filepath.Base(bf.Path), conts: map[int64]*cramCont{}}
	if c.major != 2 && c.major != 3 {
		return fmt.Errorf("不支持 CRAM %d.%d（支持 2.x、3.0 和 3.1），请先用 samtools 转换", c.major, c.minor)
	}
	h, err := c.header(26)
	if err != nil {
		return err
	}
	b := make([]byte, h.next-h.data)
	if _, err := bf.f.ReadAt(b, h.data); err != nil {
		return io.ErrUnexpectedEOF
	}
	r := &crBuf{b: b}
	blk, err := c.block(r)
	if err != nil {
		return err
	}
	text, err := blk.data(c, new(codecMem))
	if err != nil {
		return err
	}
	if len(text) < 4 {
		return errCramData
	}
	n := int(le32(text))
	if n < 0 || n > len(text)-4 {
		return errCramData
	}
	bf.Header = strings.TrimRight(string(text[4:4+n]), "\x00")
	c.first = h.next
	bf.refByName = map[string]int{}
	for _, line := range strings.Split(bf.Header, "\n") {
		f := strings.Split(strings.TrimRight(line, "\r"), "\t")
		switch f[0] {
		case "@SQ":
			var rf Ref
			for _, x := range f[1:] {
				if strings.HasPrefix(x, "SN:") {
					rf.Name = x[3:]
				} else if strings.HasPrefix(x, "LN:") {
					rf.Len, _ = strconv.ParseInt(x[3:], 10, 64)
				}
			}
			bf.refByName[rf.Name] = len(bf.Refs)
			bf.Refs = append(bf.Refs, rf)
		case "@RG":
			id := ""
			for _, x := range f[1:] {
				if strings.HasPrefix(x, "ID:") {
					id = x[3:]
				}
			}
			c.rg = append(c.rg, id)
		}
	}
	if k := len(c.rg); k > 0 && c.rg[k-1] == "UNKNOWN" {
		c.unknownRG = k - 1
	}
	bf.FirstVoff = uint64(c.first) << 16
	bf.cram = c
	return nil
}

// header reads the container header at off.
func (c *cramFile) header(off int64) (*cramCont, error) {
	size := c.bf.Size
	for n := int64(1 << 10); ; n *= 16 {
		n = min(n, size-off)
		if n <= 0 {
			return nil, io.EOF
		}
		b := make([]byte, n)
		if _, err := c.bf.f.ReadAt(b, off); err != nil && err != io.EOF {
			return nil, err
		}
		r := &crBuf{b: b}
		length := int64(int32(r.u32()))
		h := &cramCont{off: off, tid: r.itf8(), start: r.itf8(), span: r.itf8(), nrec: r.itf8()}
		if c.major >= 3 {
			h.counter = r.ltf8()
		} else {
			h.counter = int64(r.itf8())
		}
		r.ltf8() // bases
		r.itf8() // blocks
		k := r.itf8()
		if k < 0 || k > 1_000_000 {
			return nil, c.damaged(off)
		}
		if int64(k) < n {
			for i := int32(0); i < k; i++ {
				h.marks = append(h.marks, r.itf8())
			}
		} else {
			r.bad = true
		}
		end := r.p
		if c.major >= 3 {
			crc := r.u32()
			if !r.bad && crc32.ChecksumIEEE(b[:end]) != crc {
				return nil, c.damaged(off)
			}
		}
		if r.bad {
			if n == size-off {
				return nil, fmt.Errorf("CRAM 文件不完整（在 %d 处中断）", off)
			}
			continue
		}
		h.data = off + int64(r.p)
		h.next = h.data + length
		if length < 0 || h.next > size {
			return nil, fmt.Errorf("CRAM 文件不完整（在 %d 处中断）", off)
		}
		last := int32(0)
		for _, m := range h.marks {
			if m < last || int64(m) > length {
				return nil, c.damaged(off)
			}
			last = m
		}
		return h, nil
	}
}

func (c *cramFile) damaged(off int64) error {
	return fmt.Errorf("%w @ %d", errCramData, off)
}

// slicesOf lists the slices of a container.
func (h *cramCont) slicesOf() []cramSlice {
	if h.nrec == 0 {
		return nil
	}
	out := make([]cramSlice, len(h.marks))
	for i, m := range h.marks {
		end := h.next - h.data
		if i+1 < len(h.marks) {
			end = int64(h.marks[i+1])
		}
		out[i] = cramSlice{h.off, m, int32(end - int64(m))}
	}
	return out
}

// container returns the container at off with its compression header.
func (c *cramFile) container(off int64) (*cramCont, error) {
	c.mu.Lock()
	h := c.conts[off]
	c.mu.Unlock()
	if h == nil {
		n, err := c.header(off)
		if err != nil {
			if err == io.EOF {
				err = c.damaged(off)
			}
			return nil, err
		}
		c.mu.Lock()
		if h = c.conts[off]; h == nil {
			h = n
			c.conts[off] = h
			if c.order = append(c.order, off); len(c.order) > 64 {
				delete(c.conts, c.order[0])
				c.order = c.order[1:]
			}
		}
		c.mu.Unlock()
	}
	h.once.Do(func() {
		if len(h.marks) == 0 {
			h.err = c.damaged(off)
			return
		}
		b := make([]byte, h.marks[0])
		if _, h.err = c.bf.f.ReadAt(b, h.data); h.err != nil {
			return
		}
		var blk *cramBlock
		if blk, h.err = c.block(&crBuf{b: b}); h.err != nil {
			return
		}
		if blk.kind != 1 {
			h.err = c.damaged(off)
			return
		}
		var d []byte
		if d, h.err = blk.data(c, new(codecMem)); h.err == nil {
			h.comp, h.err = parseCramComp(d)
		}
		if h.err != nil {
			h.err = fmt.Errorf("%w @ %d", h.err, off)
		}
	})
	return h, h.err
}

// ------------------------------------------------------------------ blocks

type cramBlock struct {
	method, kind byte
	id           int32
	raw          int // uncompressed size
	comp         []byte
	head         uint32 // CRC-32 of the header
	crc          uint32
	buf          crBuf // uncompressed data
	ready        bool
	err          error
}

// block splits a block off r without decompressing it.
func (c *cramFile) block(r *crBuf) (*cramBlock, error) {
	p := r.p
	b := &cramBlock{method: r.u8(), kind: r.u8(), id: r.itf8()}
	csize := int(r.itf8())
	b.raw = int(r.itf8())
	q := r.p
	b.comp = r.take(csize)
	if c.major >= 3 {
		b.crc = r.u32()
	}
	if r.bad || b.raw < 0 || b.method == 0 && b.raw != csize {
		return nil, errCramData
	}
	b.head = crc32.ChecksumIEEE(r.b[p:q])
	return b, nil
}

// check compares the checksum of the block.
func (b *cramBlock) check(c *cramFile) error {
	if c.major >= 3 && crc32.Update(b.head, crc32.IEEETable, b.comp) != b.crc {
		return fmt.Errorf("%w（CRC 不符）", errCramData)
	}
	return nil
}

// data returns the uncompressed data, which stay valid until m is reset.
func (b *cramBlock) data(c *cramFile, m *codecMem) ([]byte, error) {
	if !b.ready {
		b.ready = true
		if b.err = b.check(c); b.err == nil {
			b.buf.b, b.err = m.inflate(b.method, b.comp, b.raw)
		}
	}
	return b.buf.b, b.err
}

// --------------------------------------------------------------- encodings

// data series
const (
	dsBF = iota
	dsCF
	dsRI
	dsRL
	dsAP
	dsRG
	dsRN
	dsMF
	dsNS
	dsNP
	dsTS
	dsNF
	dsTL
	dsFN
	dsFC
	dsFP
	dsDL
	dsBB
	dsQQ
	dsBS
	dsIN
	dsRS
	dsPD
	dsHC
	dsSC
	dsMQ
	dsBA
	dsQS
	dsCount
)

const cramSeriesNames = "BFCFRIRLAPRGRNMFNSNPTSNFTLFNFCFPDLBBQQBSINRSPDHCSCMQBAQS"

const (
	encNone     = 0
	encExternal = 1
	encHuffman  = 3
	encArrayLen = 4
	encStop     = 5
	encBeta     = 6
	encSubexp   = 7
	encGamma    = 9
	encConst    = 100 // a Huffman code of one symbol and no bits
)

// cramEnc describes how the values of a data series are stored.
type cramEnc struct {
	kind     uint8
	stop     byte
	id       int32 // external block
	off      int32 // beta, gamma, subexponential: offset; encConst: the value
	n        int32 // beta: bits; subexponential: k
	syms     []int32
	first    [33]uint32 // Huffman: first code of a length
	at, num  [33]int32  // its place in syms; number of codes of the length
	maxLen   int
	len, val *cramEnc // encArrayLen
}

type cramTag struct {
	t   [3]byte
	enc *cramEnc
}

// cramComp is the compression header of a container.
type cramComp struct {
	names, delta, needRef, qualFwd bool
	subst                          [5][4]byte
	tags                           [][]cramTag
	ser                            [dsCount]*cramEnc
}

func parseCramEnc(r *crBuf, depth int) *cramEnc {
	kind, size := r.itf8(), r.itf8()
	p := &crBuf{b: r.take(int(size))}
	if r.bad {
		return nil
	}
	e := &cramEnc{kind: uint8(kind)}
	switch kind {
	case encNone:
		return nil
	case encExternal:
		e.id = p.itf8()
	case encHuffman:
		n := int(p.itf8())
		if n < 0 || n > len(p.b) {
			r.bad = true
			return nil
		}
		type code struct{ sym, len int32 }
		codes := make([]code, n)
		for i := range codes {
			codes[i].sym = p.itf8()
		}
		if int(p.itf8()) != n {
			p.bad = true
		}
		for i := range codes {
			codes[i].len = p.itf8()
			if codes[i].len < 0 || codes[i].len > 31 {
				p.bad = true
			}
		}
		if p.bad || n == 0 {
			r.bad = r.bad || p.bad
			return nil
		}
		if n == 1 && codes[0].len == 0 {
			e.kind, e.off = encConst, codes[0].sym
			return e
		}
		sort.Slice(codes, func(i, j int) bool {
			return codes[i].len < codes[j].len || codes[i].len == codes[j].len && codes[i].sym < codes[j].sym
		})
		v, l := uint32(0), codes[0].len
		for i, c := range codes {
			if c.len > l {
				v <<= uint(c.len - l)
				l = c.len
			}
			if e.num[l] == 0 {
				e.first[l], e.at[l] = v, int32(i)
			}
			e.num[l]++
			e.syms = append(e.syms, c.sym)
			v++
		}
		e.maxLen = int(l)
	case encArrayLen:
		if depth > 0 {
			r.bad = true
			return nil
		}
		e.len = parseCramEnc(p, 1)
		e.val = parseCramEnc(p, 1)
		if e.len == nil || e.val == nil {
			p.bad = true
		}
	case encStop:
		e.stop = p.u8()
		e.id = p.itf8()
	case encBeta, encSubexp:
		e.off, e.n = p.itf8(), p.itf8()
		if e.n < 0 || e.n > 32 {
			p.bad = true
		}
	case encGamma:
		e.off = p.itf8()
	default: // Golomb codes: no program has ever written them
		p.bad = true
	}
	if p.bad {
		r.bad = true
		return nil
	}
	return e
}

func parseCramComp(b []byte) (*cramComp, error) {
	r := &crBuf{b: b}
	c := &cramComp{names: true, delta: true, needRef: true, qualFwd: true}
	const bases = "ACGTN"
	matrix := func(sm []byte) {
		for i := range c.subst {
			sh := 6
			for j := 0; j < 5; j++ {
				if j != i {
					c.subst[i][sm[i]>>sh&3] = bases[j]
					sh -= 2
				}
			}
		}
	}
	matrix([]byte{0x1b, 0x1b, 0x1b, 0x1b, 0x1b})
	size := int(r.itf8())
	end := r.p + size
	var lists [][][3]byte
	for i, n := 0, int(r.itf8()); i < n && !r.bad; i++ {
		k := r.take(2)
		if k == nil {
			break
		}
		switch string(k) {
		case "RN":
			c.names = r.u8() != 0
		case "AP":
			c.delta = r.u8() != 0
		case "RR":
			c.needRef = r.u8() != 0
		case "QO":
			c.qualFwd = r.u8() != 0
		case "SM":
			if sm := r.take(5); sm != nil {
				matrix(sm)
			}
		case "TD":
			d := r.take(int(r.itf8()))
			for len(d) > 0 {
				i := bytes.IndexByte(d, 0)
				if i < 0 {
					i = len(d)
				}
				if i%3 != 0 {
					r.bad = true
					break
				}
				l := make([][3]byte, i/3)
				for j := range l {
					copy(l[j][:], d[3*j:])
				}
				lists = append(lists, l)
				d = d[min(i+1, len(d)):]
			}
		default: // MI, UI, PI of old files: one byte
			r.u8()
		}
	}
	if r.bad || r.p != end {
		return nil, errCramData
	}
	size = int(r.itf8())
	end = r.p + size
	for i, n := 0, int(r.itf8()); i < n && !r.bad; i++ {
		k := string(r.take(2))
		e := parseCramEnc(r, 0)
		for s := 0; s < dsCount; s++ {
			if k == cramSeriesNames[2*s:2*s+2] {
				c.ser[s] = e
			}
		}
	}
	if r.bad || r.p != end {
		return nil, errCramData
	}
	size = int(r.itf8())
	end = r.p + size
	tags := map[int32]*cramEnc{}
	for i, n := 0, int(r.itf8()); i < n && !r.bad; i++ {
		k := r.itf8()
		tags[k] = parseCramEnc(r, 0)
	}
	if r.bad || r.p != end {
		return nil, errCramData
	}
	for _, l := range lists {
		var ts []cramTag
		for _, t := range l {
			ts = append(ts, cramTag{t, tags[int32(t[0])<<16|int32(t[1])<<8|int32(t[2])]})
		}
		c.tags = append(c.tags, ts)
	}
	return c, nil
}

// bitBuf reads the core data block: bits, most significant first.
type bitBuf struct {
	b   []byte
	p   int // in bits
	bad bool
}

func (r *bitBuf) bits(n int32) uint32 {
	if r.p+int(n) > 8*len(r.b) {
		r.bad = true
		return 0
	}
	v := uint32(0)
	for ; n > 0; n-- {
		v = v<<1 | uint32(r.b[r.p>>3]>>(7-r.p&7)&1)
		r.p++
	}
	return v
}

// cramDec reads the values of a data series from the blocks of a slice.
type cramDec struct {
	kind     uint8
	enc      *cramEnc
	buf      *crBuf // external data
	core     *bitBuf
	len, val *cramDec
	tmp      []byte
	lim      uint8 // bytes below it are integers: 0x80 for external data, or 0
	on       bool  // wanted, or its block is shared with something wanted
}

// small returns the next integer if it is a byte of external data, as most
// are, or else -1.
func (d *cramDec) small() int32 {
	r := d.buf
	if p := r.p; p < len(r.b) && r.b[p] < d.lim {
		r.p = p + 1
		return int32(r.b[p])
	}
	return -1
}

func (d *cramDec) int() int32 {
	switch d.kind {
	case encExternal:
		r := d.buf
		if p := r.p; p+1 < len(r.b) && r.b[p] < 0xc0 {
			if r.b[p] < 0x80 {
				r.p = p + 1
				return int32(r.b[p])
			}
			r.p = p + 2
			return int32(r.b[p]&0x3f)<<8 | int32(r.b[p+1])
		}
		return r.itf8()
	case encConst:
		return d.enc.off
	case encHuffman:
		e, v := d.enc, uint32(0)
		for l := 1; l <= e.maxLen; l++ {
			v = v<<1 | d.core.bits(1)
			if k := int32(v - e.first[l]); e.num[l] > 0 && v >= e.first[l] && k < e.num[l] {
				return e.syms[e.at[l]+k]
			}
		}
		d.core.bad = true
	case encBeta:
		return int32(d.core.bits(d.enc.n)) - d.enc.off
	case encGamma:
		n := int32(0)
		for d.core.bits(1) == 0 {
			if n++; n > 31 || d.core.bad {
				d.core.bad = true
				return 0
			}
		}
		return int32(1<<n|d.core.bits(n)) - d.enc.off
	case encSubexp:
		n := int32(0)
		for d.core.bits(1) == 1 {
			if n++; n > 31 || d.core.bad {
				d.core.bad = true
				return 0
			}
		}
		k := d.enc.n
		if n == 0 {
			return int32(d.core.bits(k)) - d.enc.off
		}
		n += k - 1
		if n > 31 {
			d.core.bad = true
			return 0
		}
		return int32(1<<n|d.core.bits(n)) - d.enc.off
	default:
		d.core.bad = true
	}
	return 0
}

func (d *cramDec) byte() byte {
	if d.kind == encExternal {
		return d.buf.u8()
	}
	return byte(d.int())
}

// take reads n single-byte values. The result is valid until the next call.
func (d *cramDec) take(n int) []byte {
	if n <= 0 {
		d.core.bad = d.core.bad || n < 0
		return nil
	}
	if d.kind == encExternal {
		return d.buf.take(n)
	}
	if n > maxCramBlock || d.kind != encConst && n > 8*len(d.core.b)-d.core.p {
		d.core.bad = true
		return nil
	}
	d.tmp = d.tmp[:0]
	for ; n > 0; n-- {
		d.tmp = append(d.tmp, byte(d.int()))
	}
	return d.tmp
}

// array reads a byte array. The result is valid until the next call.
func (d *cramDec) array() []byte {
	switch d.kind {
	case encStop:
		r := d.buf
		i := bytes.IndexByte(r.b[r.p:], d.enc.stop)
		if i < 0 {
			r.bad = true
			return nil
		}
		v := r.b[r.p : r.p+i]
		r.p += i + 1
		return v
	case encArrayLen:
		return d.val.take(int(d.len.int()))
	case encExternal, encConst, encHuffman: // one byte
		return d.take(1)
	}
	d.core.bad = true
	return nil
}

// ------------------------------------------------------------------ slices

// cramRec is a record while its slice is decoded.
type cramRec struct {
	flag             uint16
	mq               uint8
	mate             int32 // the next fragment of the template in the slice, or -1
	tid, pos, end    int32 // 1-based, end inclusive
	len              int32 // of SEQ
	rg               int32
	mateTid, matePos int32
	tlen             int32
	hasTlen          bool // stored; otherwise it follows from the mate
	done             bool // see mates
	name0, name1     int32
	nameAt           int32 // or its number in the names of the slice, from 1 on
	cig0, cig1       int32
	seq0, qual0      int32 // in seq; in qual, or in the block of the scores
	inBlock          bool
	aux0, aux1       int32
}

// cramScratch is the memory a worker needs for decoding.
type cramScratch struct {
	recs                 []cramRec
	name, seq, qual, aux []byte
	md                   []byte
	cig                  []uint32
	raw                  []byte
	mem                  codecMem
	ser                  [dsCount]cramDec
}

var cramScratchPool = sync.Pool{New: func() any { return new(cramScratch) }}

// cramSliceData is a decoded slice: BAM records, each with its length before
// it.
type cramSliceData struct {
	mem  []byte
	at   []int32 // where the records begin, and the end
	addr int64
	next int64 // address of the end of the slice
	need cramNeed
	head sliceHead // tid, start and span
	// positions go back within the slice: the file is not sorted
	unsorted bool
}

func (d *cramSliceData) n() int { return len(d.at) - 1 }

// decode reads and decodes a slice; the result may use the memory of old.
func (c *cramFile) decode(s cramSlice, need cramNeed, old *cramSliceData) (*cramSliceData, error) {
	o, err := c.open(s, need)
	if err != nil {
		return nil, err
	}
	return o.finish(old)
}

// cramOpen is a slice that has been read and split into its blocks. It ends
// with finish or drop.
type cramOpen struct {
	s    cramSlice
	size int64
	sl   *cramSliceDec
	nrec int
}

// trouble turns a panic, which only damaged data can cause, into an error,
// and says where that was.
func (s cramSlice) trouble(x any, err error) error {
	if x != nil {
		err = errCramData
	}
	if errors.Is(err, errCramData) {
		err = fmt.Errorf("%w（容器 @%d 的切片 @%d）", err, s.cont, s.rel)
	}
	return err
}

func (o *cramOpen) drop() { cramScratchPool.Put(o.sl.w) }

func (c *cramFile) open(s cramSlice, need cramNeed) (_ *cramOpen, err error) {
	h, err := c.container(s.cont)
	if err != nil {
		return nil, err
	}
	at := h.data + int64(s.rel)
	size := int64(-1)
	for _, x := range h.slicesOf() {
		if x.rel == s.rel {
			size = int64(x.size)
		}
	}
	if size < 0 {
		return nil, &wrongIndex{bf: c.bf, at: fmt.Sprintf("所指的位置 %d 没有切片", s.addr())}
	}
	w := cramScratchPool.Get().(*cramScratch)
	defer func() {
		if x := recover(); x != nil || err != nil {
			cramScratchPool.Put(w)
			err = s.trouble(x, err)
		}
	}()
	w.mem.reset()
	if int64(cap(w.raw)) < size+inSlack {
		w.raw = make([]byte, size+size/4+inSlack)
	}
	raw := w.raw[:size]
	var t0 time.Time
	if prof.on {
		t0 = time.Now()
	}
	if _, err := c.bf.f.ReadAt(raw, at); err != nil {
		return nil, fmt.Errorf("读取 CRAM 切片 @%d 失败: %w", at, err)
	}
	if prof.on { // the caller books the whole time as decompression
		d := int64(time.Since(t0))
		prof.tRead.Add(d)
		prof.tInflate.Add(-d)
	}
	r := &crBuf{b: raw}
	hb, err := c.block(r)
	if err != nil {
		return nil, err
	}
	hd, err := hb.data(c, &w.mem)
	if err != nil {
		return nil, err
	}
	// slice header
	q := &crBuf{b: hd}
	sl := &cramSliceDec{c: c, h: h, w: w, need: need}
	sl.tid, sl.start, sl.span = q.itf8(), q.itf8(), q.itf8()
	nrec := int(q.itf8())
	if c.major >= 3 {
		sl.counter = q.ltf8()
	} else {
		sl.counter = int64(q.itf8())
	}
	nblk := int(q.itf8())
	for i, k := 0, int(q.itf8()); i < k && !q.bad; i++ {
		q.itf8()
	}
	sl.embedded = q.itf8()
	copy(sl.md5[:], q.take(16))
	if q.bad || hb.kind != 2 || nblk < 1 || nblk > 10000 || nrec < 0 || nrec > len(raw)*1000+1000 {
		return nil, errCramData
	}
	sl.blocks = make(map[int32]*cramBlock, nblk)
	for i := 0; i < nblk; i++ {
		b, err := c.block(r)
		if err != nil {
			return nil, err
		}
		if b.kind == 5 {
			d, err := b.data(c, &w.mem)
			if err != nil {
				return nil, err
			}
			sl.core.b = d
		} else if b.kind == 4 {
			sl.blocks[b.id] = b
		}
	}
	return &cramOpen{s, size, sl, nrec}, nil
}

// finish decodes the records.
func (o *cramOpen) finish(old *cramSliceData) (_ *cramSliceData, err error) {
	s, sl, w, nrec := o.s, o.sl, o.sl.w, o.nrec
	defer func() {
		err = s.trouble(recover(), err)
		o.drop()
	}()
	if cap(w.recs) < nrec {
		w.recs = make([]cramRec, nrec+nrec/4)
	}
	w.recs = w.recs[:nrec]
	if err := sl.bind(); err != nil {
		return nil, err
	}
	if err := sl.records(); err != nil {
		return nil, err
	}
	if err := sl.mates(); err != nil {
		return nil, err
	}
	d, err := sl.bam(old)
	if err != nil {
		return nil, err
	}
	d.addr, d.next, d.need, d.unsorted = s.addr(), s.addr()+o.size, sl.need, sl.unsorted
	d.head = sliceHead{tid: sl.tid, start: int64(sl.start), span: int64(sl.span)}
	return d, nil
}

// scores is the block of the base qualities if it is large, needed, and
// compressed with rANS 4x8, which takes most of the time then.
func (o *cramOpen) scores() *cramBlock {
	e := o.sl.h.comp.ser[dsQS]
	if o.sl.need&cnQual == 0 || e == nil || e.kind != encExternal {
		return nil
	}
	if b := o.sl.blocks[e.id]; b != nil && b.method == 4 && !b.ready && b.raw >= 1<<16 {
		return b
	}
	return nil
}

// cramNext holds a slice whose qualities were decoded together with those of
// the one before it.
type cramNext struct{ o *cramOpen }

// decode is cramFile.decode for slices one after the other; next is the one
// after s, if the caller will want it as well.
func (n *cramNext) decode(c *cramFile, s cramSlice, need cramNeed, old *cramSliceData, next *cramSlice) (*cramSliceData, error) {
	o := n.o
	n.o = nil
	if o != nil && (o.s != s || o.sl.c != c || o.sl.need != need) {
		o.drop()
		o = nil
	}
	if o == nil {
		var err error
		if o, err = c.open(s, need); err != nil {
			return nil, err
		}
		if a := o.scores(); a != nil && next != nil {
			if p, err := c.open(*next, need); err == nil { // else that comes up when it is its turn
				n.o = p
				if b := p.scores(); b != nil && a.check(c) == nil && b.check(c) == nil {
					if x, y, ok := pair4x8(&o.sl.w.mem, a.comp, a.raw, &p.sl.w.mem, b.comp, b.raw); ok {
						a.ready, a.buf.b = true, x
						b.ready, b.buf.b = true, y
					}
				}
			}
		}
	}
	return o.finish(old)
}

func (n *cramNext) drop() {
	if n.o != nil {
		n.o.drop()
		n.o = nil
	}
}

// cramSliceDec is a slice while it is decoded.
type cramSliceDec struct {
	c                *cramFile
	h                *cramCont
	w                *cramScratch
	need             cramNeed
	tid, start, span int32
	counter          int64
	embedded         int32
	md5              [16]byte
	blocks           map[int32]*cramBlock
	core             bitBuf
	bases            bool // decode SEQ (which includes what NM needs)
	tags             []*cramDec
	lists            [][]*cramDec // for each list of tags; nil: not wanted
	unsorted         bool
	win              refWindow
	names            *tokNames // read names whose text is not made yet
	nname            int32     // used of them
}

// bind connects the data series that are needed with their blocks. A series
// that shares a block with a needed one has to be decoded as well.
func (s *cramSliceDec) bind() error {
	comp, w := s.h.comp, s.w
	s.bases = s.need&(cnSeq|cnNM|cnRest) != 0
	var on [dsCount]bool
	for _, d := range [...]int{dsBF, dsCF, dsRL, dsAP, dsRG, dsMF, dsNF, dsFN, dsFC, dsFP, dsDL, dsIN, dsRS, dsPD, dsHC, dsSC, dsMQ, dsBB} {
		on[d] = true
	}
	on[dsRI] = s.tid == -2
	on[dsRN] = s.need&(cnName|cnPair) != 0
	on[dsNS], on[dsNP], on[dsTS] = s.need&cnMate != 0, s.need&cnMate != 0, s.need&cnRest != 0
	on[dsBS], on[dsBA] = s.bases, s.bases
	on[dsQS], on[dsQQ] = s.need&cnQual != 0, s.need&cnQual != 0
	tagOn := map[*cramEnc]bool{}
	all := map[*cramEnc]bool{}
	for _, l := range comp.tags {
		for _, t := range l {
			if t.enc != nil {
				all[t.enc] = true
				if s.need.tag(t.t[0], t.t[1]) {
					tagOn[t.enc] = true
				}
			}
		}
	}
	// blocks in use; -1 << 31 stands for the core block
	const core = math.MinInt32
	used := map[int32]bool{}
	var uses func(e *cramEnc, fn func(int32))
	uses = func(e *cramEnc, fn func(int32)) {
		switch {
		case e == nil || e.kind == encConst:
		case e.kind == encExternal || e.kind == encStop:
			fn(e.id)
		case e.kind == encArrayLen:
			uses(e.len, fn)
			uses(e.val, fn)
		default:
			fn(core)
		}
	}
	mark := func(id int32) { used[id] = true }
	for i := range on {
		if on[i] {
			uses(comp.ser[i], mark)
		}
	}
	for e := range tagOn {
		uses(e, mark)
	}
	for again := true; again; {
		again = false
		shared := func(e *cramEnc) (x bool) {
			uses(e, func(id int32) { x = x || used[id] })
			return
		}
		for i := range on {
			if !on[i] && shared(comp.ser[i]) {
				on[i], again = true, true
				uses(comp.ser[i], mark)
			}
		}
		for e := range all {
			if !tagOn[e] && shared(e) {
				tagOn[e], again = true, true
				uses(e, mark)
			}
		}
		if len(tagOn) > 0 && !on[dsTL] {
			on[dsTL], again = true, true
			uses(comp.ser[dsTL], mark)
		}
	}
	s.gunzip(used)
	// Names of CRAM 3.1 in a block of their own: only some are needed
	if e := comp.ser[dsRN]; on[dsRN] && s.need&cnName == 0 && e != nil && e.kind == encStop && e.stop == 0 {
		alone := true
		count := func(id int32) { alone = alone && id != e.id }
		for i, x := range comp.ser {
			if i != dsRN {
				uses(x, count)
			}
		}
		for x := range all {
			uses(x, count)
		}
		if b := s.blocks[e.id]; alone && b != nil && b.method == 8 && b.raw <= maxCramBlock {
			if err := b.check(s.c); err != nil {
				return err
			}
			s.names = &w.mem.names[0]
			if err := s.names.decode(&w.mem, b.comp, b.raw); err != nil {
				return err
			}
		}
	}
	var none crBuf
	var set func(d *cramDec, e *cramEnc) error
	set = func(d *cramDec, e *cramEnc) error {
		*d = cramDec{enc: e, core: &s.core, tmp: d.tmp, on: true, buf: &none}
		if e == nil {
			return nil
		}
		d.kind = e.kind
		if e.kind == encExternal {
			d.lim = 0x80
		}
		switch e.kind {
		case encExternal, encStop:
			if b := s.blocks[e.id]; b != nil {
				if _, err := b.data(s.c, &w.mem); err != nil {
					return err
				}
				d.buf = &b.buf
			}
		case encArrayLen:
			d.len, d.val = new(cramDec), new(cramDec)
			if err := set(d.len, e.len); err != nil {
				return err
			}
			return set(d.val, e.val)
		}
		return nil
	}
	for i := range w.ser {
		if !on[i] {
			w.ser[i].on = false
			continue
		}
		if i == dsRN && s.names != nil {
			w.ser[i] = cramDec{on: true, core: &s.core, buf: &none}
			continue
		}
		if err := set(&w.ser[i], comp.ser[i]); err != nil {
			return err
		}
	}
	decs := make(map[*cramEnc]*cramDec, len(tagOn))
	s.tags, s.lists = nil, make([][]*cramDec, len(comp.tags))
	for i, l := range comp.tags {
		s.lists[i] = make([]*cramDec, len(l))
		for j, t := range l {
			if !tagOn[t.enc] {
				continue
			}
			d := decs[t.enc]
			if d == nil {
				d = new(cramDec)
				if err := set(d, t.enc); err != nil {
					return err
				}
				decs[t.enc] = d
				s.tags = append(s.tags, d)
			}
			s.lists[i][j] = d
		}
	}
	return nil
}

// gunzip decompresses the gzip blocks that are needed, several at a time.
// What fails is left to cramBlock.data, which finds the reason.
func (s *cramSliceDec) gunzip(used map[int32]bool) {
	m := &s.w.mem
	m.jobs = m.jobs[:0]
	var blks [64]*cramBlock
	for id := range used {
		b := s.blocks[id]
		if b == nil || b.ready || b.method != 1 || b.raw <= 0 || b.raw > maxCramBlock || len(m.jobs) == len(blks) {
			continue
		}
		in, crc, ok := gzipBody(b.comp, b.raw)
		if !ok || s.c.major >= 3 && crc32.Update(b.head, crc32.IEEETable, b.comp) != b.crc {
			continue
		}
		blks[len(m.jobs)] = b
		m.jobs = append(m.jobs, infJob{in: in, out: m.bytes(b.raw), crc: crc, check: true})
	}
	if len(m.jobs) == 0 {
		return
	}
	m.z.decode(m.jobs)
	for i := range m.jobs {
		if m.jobs[i].err == nil {
			blks[i].ready, blks[i].buf.b = true, m.jobs[i].out
		}
	}
}

// bad tells whether data ran out somewhere.
func (s *cramSliceDec) bad() bool {
	if s.core.bad {
		return true
	}
	for i := range s.w.ser {
		if d := &s.w.ser[i]; d.on && (d.buf.bad || d.len != nil && (d.len.buf.bad || d.val.buf.bad)) {
			return true
		}
	}
	for _, d := range s.tags {
		if d.buf.bad || d.len != nil && (d.len.buf.bad || d.val.buf.bad) {
			return true
		}
	}
	return false
}

var errCramSpan = errors.New("CRAM 切片头写的坐标范围比其中的比对短，按索引读取会漏掉 reads；请用 samtools view -C 重写该文件")

// records decodes the data series into w.recs.
func (s *cramSliceDec) records() error {
	c, w, comp := s.c, s.w, s.h.comp
	ser := &w.ser
	w.name, w.seq, w.qual, w.aux, w.cig = w.name[:0], w.seq[:0], w.qual[:0], w.aux[:0], w.cig[:0]
	nref := int32(len(c.bf.Refs))
	if s.bases {
		if err := s.openRef(); err != nil {
			return err
		}
	}
	last := s.start
	for i := range w.recs {
		x := &w.recs[i]
		*x = cramRec{mate: -1, mateTid: -1, rg: -1, tid: s.tid}
		bf, cf := ser[dsBF].small(), ser[dsCF].small()
		if bf < 0 {
			bf = ser[dsBF].int()
		}
		if cf < 0 {
			cf = ser[dsCF].int()
		}
		if bf < 0 || bf > 0xffff {
			return errCramData
		}
		x.flag = uint16(bf)
		if s.tid == -2 {
			x.tid = ser[dsRI].int()
		}
		if x.tid < -1 || x.tid >= nref {
			return errCramData
		}
		rlen := ser[dsRL].int()
		if rlen < 0 {
			return errCramData
		}
		if x.pos = ser[dsAP].small(); x.pos < 0 {
			x.pos = ser[dsAP].int()
		}
		if comp.delta {
			x.pos += last
			last = x.pos
		}
		if s.tid >= 0 && x.pos < s.start {
			return errCramData
		}
		if i > 0 && x.tid >= 0 && x.tid == w.recs[i-1].tid && x.pos < w.recs[i-1].pos {
			s.unsorted = true
		}
		if x.rg = ser[dsRG].small(); x.rg < 0 {
			x.rg = ser[dsRG].int()
		}
		if x.rg == int32(c.unknownRG) {
			x.rg = -1
		}
		if x.rg < -1 || int(x.rg) >= len(c.rg) {
			return errCramData
		}
		if comp.names && ser[dsRN].on {
			s.readName(x)
		}
		switch {
		case cf&2 != 0: // detached
			mf := ser[dsMF].int()
			if !comp.names && ser[dsRN].on {
				s.readName(x)
			}
			if ser[dsNS].on {
				x.mateTid = ser[dsNS].int()
				if x.mateTid < -1 || x.mateTid >= nref {
					return errCramData
				}
			}
			if ser[dsNP].on {
				x.matePos = ser[dsNP].int()
			}
			if ser[dsTS].on {
				x.tlen = ser[dsTS].int()
			}
			x.hasTlen = true
			if mf&1 != 0 {
				x.flag |= fPaired | fMateRev
			}
			if mf&2 != 0 {
				x.flag |= fMateUnmap
			}
			if x.flag&fPaired == 0 {
				x.mateTid = -1
			}
		case cf&4 != 0:
			x.mate = ser[dsNF].int() + int32(i) + 1
			if x.mate <= int32(i) || int(x.mate) >= len(w.recs) {
				return errCramData
			}
			fallthrough
		default:
			if cf&16 != 0 && ser[dsTS].on { // TLEN differs from what the mates give
				x.tlen, x.hasTlen = ser[dsTS].int(), true
			}
		}
		if x.name1-x.name0 > 254 {
			return errCramData
		}
		x.aux0 = int32(len(w.aux))
		hasMD, hasNM := false, false
		if ser[dsTL].on {
			tl := ser[dsTL].small()
			if tl < 0 {
				tl = ser[dsTL].int()
			}
			if tl < 0 || int(tl) >= len(comp.tags) {
				return errCramData
			}
			for k, t := range comp.tags[tl] {
				if t.t[0] == 'M' && t.t[1] == 'D' {
					hasMD = true
				} else if t.t[0] == 'N' && t.t[1] == 'M' {
					hasNM = true
				}
				d := s.lists[tl][k]
				if d == nil {
					if t.enc == nil {
						return errCramData
					}
					continue
				}
				v := d.array()
				if t.t == [3]byte{'c', 'F', 'C'} && len(v) == 1 { // which tags samtools must not make up
					hasMD = hasMD || v[0]&1 != 0
					hasNM = hasNM || v[0]&2 != 0
					continue
				}
				if !s.need.tag(t.t[0], t.t[1]) {
					continue
				}
				w.aux = append(append(w.aux, t.t[0], t.t[1], t.t[2]), v...)
			}
		}
		x.cig0 = int32(len(w.cig))
		x.seq0, x.qual0 = int32(len(w.seq)), int32(len(w.qual))
		x.len = rlen
		if x.flag&fUnmapped != 0 {
			x.end = x.pos
			var seq []byte
			if ser[dsBA].on {
				seq = ser[dsBA].take(int(rlen))
			}
			if s.bases {
				w.seq = append(w.seq, seq...)
			}
			if err := s.quals(x, cf, rlen); err != nil {
				return err
			}
		} else {
			if x.pos <= 0 {
				return errCramData
			}
			var err error
			if s.bases || cf&1 == 0 && (ser[dsQS].on || ser[dsQQ].on) {
				err = s.mapped(x, cf, hasMD, hasNM)
			} else {
				err = s.shape(x, cf)
			}
			if err != nil {
				return err
			}
			if cf&8 != 0 {
				x.len = 0
			}
			// indexes are made of what the slice header says
			if s.tid >= 0 && x.end >= s.start+s.span && int64(s.start)+int64(s.span) <= c.bf.Refs[s.tid].Len && !c.ownSpans.Load() {
				return errCramSpan
			}
		}
		x.cig1 = int32(len(w.cig))
		x.aux1 = int32(len(w.aux))
		if !comp.qualFwd && ser[dsQS].on && x.flag&fReverse != 0 {
			q := w.qual[x.qual0:]
			for a, b := 0, len(q)-1; a < b; a, b = a+1, b-1 {
				q[a], q[b] = q[b], q[a]
			}
		}
		if i&63 == 63 && s.bad() || len(w.seq)|len(w.qual)|len(w.aux) > maxCramBlock {
			return errCramData
		}
	}
	if s.bad() {
		return errCramData
	}
	return nil
}

func (s *cramSliceDec) readName(x *cramRec) {
	if s.names != nil {
		if s.nname++; int(s.nname) > len(s.names.names) {
			s.core.bad = true
			s.nname = 0
		}
		x.nameAt = s.nname
		return
	}
	w := s.w
	x.name0 = int32(len(w.name))
	w.name = append(w.name, w.ser[dsRN].array()...)
	x.name1 = int32(len(w.name))
}

// appendName appends the name of a record; ok is false if it has none.
func (s *cramSliceDec) appendName(b []byte, x *cramRec) (_ []byte, ok bool) {
	n := len(b)
	if s.names == nil {
		b = append(b, s.w.name[x.name0:x.name1]...)
	} else if x.nameAt > 0 {
		b = s.names.appendName(b, int(x.nameAt)-1)
	}
	return b, len(b) > n
}

// mateNear tells whether the mate of a record may cover the same positions.
// The two sides agree: a record that starts first is near if its mate starts
// within it, the other one if the first may reach it.
func (s *cramSliceDec) mateNear(i int) bool {
	x := &s.w.recs[i]
	if x.flag&fPaired == 0 || x.flag&(fSecondary|fSupp) != 0 || x.mateTid != x.tid || x.matePos > x.end {
		return false
	}
	if x.matePos >= x.pos || x.mate < 0 {
		return true
	}
	m := &s.w.recs[x.mate]
	return m.end >= x.pos || int(m.mate) != i // more than two records: too much to think about
}

// quals reads the quality scores that follow the bases of a record. They
// stay where they are if the block has them in the order of the read.
func (s *cramSliceDec) quals(x *cramRec, cf, n int32) error {
	w, d := s.w, &s.w.ser[dsQS]
	if !d.on && !w.ser[dsQQ].on {
		return nil
	}
	if cf&1 != 0 && d.on {
		if d.kind == encExternal && s.h.comp.qualFwd {
			x.qual0, x.inBlock = int32(d.buf.p), true
			if d.buf.take(int(n)) == nil && n != 0 {
				return errCramData
			}
			return nil
		}
		q := d.take(int(n))
		if len(q) != int(n) {
			return errCramData
		}
		w.qual = append(w.qual, q...)
		return nil
	}
	w.qual = appendFill(w.qual, 0xff, int(n))
	return nil
}

var ff4k = bytes.Repeat([]byte{0xff}, 4096)

// appendFF appends n bytes 0xff: scores or bases that are not known.
func appendFF(b []byte, n int) []byte {
	if n <= len(ff4k) {
		return append(b, ff4k[:n]...)
	}
	return appendFill(b, 0xff, n)
}

func appendFill(b []byte, v byte, n int) []byte {
	if n <= 0 {
		return b
	}
	k := len(b)
	b = slices.Grow(b, n)[:k+n]
	f := b[k:]
	f[0] = v
	for i := 1; i < n; i *= 2 {
		copy(f[i:], f[:i])
	}
	return b
}

// shape decodes the features of an aligned read when only its CIGAR is
// wanted. mapped does the same and more.
func (s *cramSliceDec) shape(x *cramRec, cf int32) error {
	w := s.w
	ser := &w.ser
	fn := ser[dsFN].small()
	if fn < 0 {
		fn = ser[dsFN].int()
	}
	if fn < 0 {
		return errCramData
	}
	rlen := int64(x.len)
	rp, sp, prev := int64(x.pos)-1, int64(0), int64(0)
	op, oplen := uint32(cMatch), int64(0)
	for ; fn > 0; fn-- {
		code := ser[dsFC].byte()
		fp := ser[dsFP].small()
		if fp < 0 {
			fp = ser[dsFP].int()
		}
		pos := int64(fp) + prev
		prev = pos
		pos-- // 0-based
		if pos < 0 || rlen != 0 && (pos > rlen || pos == rlen && code != 'N' && code != 'P' && code != 'H' && code != 'D') || s.core.bad {
			return errCramData
		}
		if pos > sp {
			if op != cMatch && oplen > 0 {
				w.cig = append(w.cig, uint32(oplen)<<4|op)
				oplen = 0
			}
			op = cMatch
			oplen += pos - sp
			rp += pos - sp
			sp = pos
		}
		o, n := uint32(cMatch), int64(1)
		switch code {
		case 'X':
			if ser[dsBS].on && ser[dsBS].byte() > 3 {
				return errCramData
			}
			sp++
			rp++
		case 'B':
			if ser[dsBA].on {
				ser[dsBA].take(1)
			}
			if ser[dsQS].on {
				ser[dsQS].take(1)
			}
			sp++
			rp++
		case 'b':
			n = int64(len(ser[dsBB].array()))
			sp += n
			rp += n
		case 'I':
			o, n = cIns, int64(len(ser[dsIN].array()))
			sp += n
		case 'i':
			if ser[dsBA].on {
				ser[dsBA].take(1)
			}
			o = cIns
			sp++
		case 'S':
			if n = int64(len(ser[dsSC].array())); oplen > 0 {
				w.cig = append(w.cig, uint32(oplen)<<4|op)
			}
			w.cig = append(w.cig, uint32(n)<<4|cSoft)
			op, oplen = cSoft, 0
			sp += n
			continue
		case 'D':
			o, n = cDel, int64(ser[dsDL].int())
			rp += n
		case 'N':
			o, n = cRefSkip, int64(ser[dsRS].int())
			rp += n
		case 'P':
			o, n = cPad, int64(ser[dsPD].int())
		case 'H':
			o, n = cHard, int64(ser[dsHC].int())
		case 'q':
			if ser[dsQQ].on {
				ser[dsQQ].array()
			}
			n = 0
		case 'Q':
			if ser[dsQS].on {
				ser[dsQS].take(1)
			}
			continue
		default:
			return errCramData
		}
		if n < 0 || s.core.bad {
			return errCramData
		}
		if op != o && oplen > 0 {
			w.cig = append(w.cig, uint32(oplen)<<4|op)
			oplen = 0
		}
		op = o
		oplen += n
	}
	if sp < rlen { // the rest matches
		if op != cMatch && oplen > 0 {
			w.cig = append(w.cig, uint32(oplen)<<4|op)
			oplen = 0
		}
		op = cMatch
		oplen += rlen - sp
		rp += rlen - sp
	}
	if oplen > 0 {
		w.cig = append(w.cig, uint32(oplen)<<4|op)
	}
	if rp > math.MaxInt32 || s.core.bad {
		return errCramData
	}
	x.end = max(int32(rp), x.pos)
	mq := ser[dsMQ].small()
	if mq < 0 {
		mq = ser[dsMQ].int()
	}
	x.mq = byte(mq)
	if cf&1 != 0 {
		return s.quals(x, cf, x.len)
	}
	return nil
}

// mapped decodes the features of an aligned read: its CIGAR and, if wanted,
// its bases, NM and MD.
func (s *cramSliceDec) mapped(x *cramRec, cf int32, hasMD, hasNM bool) error {
	w, comp := s.w, s.h.comp
	ser := &w.ser
	rlen := int64(x.len)
	var seq, qual []byte // of the read
	if s.bases {
		w.seq = appendFill(w.seq, '=', int(rlen))
		seq = w.seq[int(x.seq0):]
	}
	qon := ser[dsQS].on || ser[dsQQ].on
	if qon && cf&1 == 0 {
		w.qual = appendFill(w.qual, 0xff, int(rlen))
		qual = w.qual[int(x.qual0):]
	}
	usable := s.win.usable && x.tid >= 0
	refOK := s.bases && usable && cf&8 == 0
	doMD, doNM := refOK && !hasMD && s.need&cnRest != 0, refOK && !hasNM && s.need&(cnRest|cnNM) != 0
	w.md = w.md[:0]
	md, nm := int64(0), int64(0) // distance since the last mismatch; -1: past the end of the reference
	slen := int64(0)
	if x.tid >= 0 {
		slen = s.c.bf.Refs[x.tid].Len
	}
	mdChar := func(b byte) {
		if doMD {
			w.md = append(strconv.AppendInt(w.md, md, 10), b)
		}
		md = 0
	}
	// match takes n bases from the reference
	match := func(sp, rp, n int64) error {
		if seq == nil || n <= 0 || !usable {
			return nil
		}
		k := min(max(slen-rp, 0), n)
		ref, err := s.win.at(x.tid, rp, k)
		if err != nil {
			return err
		}
		if x.len > 0 {
			copy(seq[sp:min(sp+n, rlen)], ref)
			for j := sp + k; j < sp+n && j < rlen; j++ {
				seq[j] = 'N'
			}
		}
		if md < 0 {
			return nil
		}
		if k == n && bytes.IndexByte(ref, 'N') >= 0 {
			for _, b := range ref {
				if b == 'N' {
					mdChar('N')
					nm++
				} else {
					md++
				}
			}
			return nil
		}
		md += n
		return nil
	}
	op, oplen := uint32(cMatch), int64(0)
	push := func(o uint32, n int64) {
		if oplen > 0 && op != o {
			w.cig = append(w.cig, uint32(oplen)<<4|op)
			oplen = 0
		}
		op = o
		oplen += n
	}
	put := func(p int64, v []byte) { // read bases at p
		if seq != nil && x.len > 0 {
			copy(seq[min(p, rlen):], v)
		}
	}
	refBase := func(rp int64) (byte, error) {
		b, err := s.win.at(x.tid, rp, 1)
		if err != nil || len(b) == 0 {
			return 'N', err
		}
		return b[0], nil
	}
	setQual := func(p int64, v []byte) {
		if qual == nil || x.len == 0 {
			return
		}
		if qual[0] == 0xff {
			for i := range qual {
				qual[i] = 30 // like htslib and htsjdk
			}
		}
		copy(qual[min(p, rlen):], v)
	}
	fn := ser[dsFN].int()
	if fn < 0 {
		return errCramData
	}
	rp := int64(x.pos) - 1 // 0-based, next reference base
	sp := int64(0)         // next read base
	prev := int64(0)
	for ; fn > 0; fn-- {
		code := ser[dsFC].byte()
		pos := int64(ser[dsFP].int()) + prev
		prev = pos
		pos-- // 0-based
		if pos < 0 || x.len != 0 && (pos > rlen || pos == rlen && code != 'N' && code != 'P' && code != 'H' && code != 'D') || s.core.bad {
			return errCramData
		}
		if pos > sp {
			n := pos - sp
			if err := match(sp, rp, n); err != nil {
				return err
			}
			push(cMatch, n)
			rp += n
			sp = pos
		}
		switch code {
		case 'X':
			if ser[dsBS].on {
				v := ser[dsBS].byte()
				if v > 3 {
					return errCramData
				}
				if s.bases {
					ref := byte('N')
					if usable && rp < slen {
						var err error
						if ref, err = refBase(rp); err != nil {
							return err
						}
						mdChar(ref)
					} else if refOK {
						if md >= 0 && doMD {
							w.md = strconv.AppendInt(w.md, md, 10)
						}
						md = -1
						nm--
					}
					row := 4
					switch ref {
					case 'A':
						row = 0
					case 'C':
						row = 1
					case 'G':
						row = 2
					case 'T':
						row = 3
					}
					put(pos, comp.subst[row][v:v+1])
				}
			}
			nm++
			push(cMatch, 1)
			sp++
			rp++
		case 'S':
			v := ser[dsSC].array()
			put(pos, v)
			if oplen > 0 {
				w.cig = append(w.cig, uint32(oplen)<<4|op)
			}
			w.cig = append(w.cig, uint32(len(v))<<4|cSoft)
			op, oplen = cSoft, 0
			sp += int64(len(v))
		case 'I':
			v := ser[dsIN].array()
			put(pos, v)
			push(cIns, int64(len(v)))
			sp += int64(len(v))
			nm += int64(len(v))
		case 'i':
			if ser[dsBA].on {
				put(pos, ser[dsBA].take(1))
			}
			push(cIns, 1)
			sp++
			nm++
		case 'D':
			n := int64(ser[dsDL].int())
			if n < 0 {
				return errCramData
			}
			if refOK {
				if md >= 0 && doMD {
					w.md = strconv.AppendInt(w.md, md, 10)
				}
				k := min(max(slen-rp, 0), n)
				if k > 0 && doMD {
					ref, err := s.win.at(x.tid, rp, k)
					if err != nil {
						return err
					}
					w.md = append(append(w.md, '^'), ref...)
				}
				nm += k
				md = 0
				if k < n {
					md = -1
					if doMD && slen >= rp {
						if k == 0 {
							w.md = append(w.md, '^')
						}
						w.md = append(w.md, '0')
					}
				}
			}
			push(cDel, n)
			rp += n
		case 'N', 'P', 'H':
			d, o := dsRS, uint32(cRefSkip)
			if code == 'P' {
				d, o = dsPD, cPad
			} else if code == 'H' {
				d, o = dsHC, cHard
			}
			n := int64(ser[d].int())
			if n < 0 {
				return errCramData
			}
			push(o, n)
			if code == 'N' {
				rp += n
			}
		case 'b':
			v := ser[dsBB].array()
			put(pos, v)
			n := int64(len(v))
			if refOK {
				if md >= 0 && doMD {
					w.md = strconv.AppendInt(w.md, md, 10)
				}
				k := min(max(slen-rp, 0), n)
				if doMD && k > 0 {
					ref, err := s.win.at(x.tid, rp, k)
					if err != nil {
						return err
					}
					for j, b := range ref {
						if j > 0 {
							w.md = append(w.md, '0')
						}
						w.md = append(w.md, b)
					}
				}
				nm += k
				md = 0
			}
			push(cMatch, n)
			sp += n
			rp += n
		case 'B':
			if ser[dsBA].on {
				put(pos, ser[dsBA].take(1))
				if refOK {
					if md >= 0 && doMD {
						w.md = strconv.AppendInt(w.md, md, 10)
					}
					if rp >= slen {
						md = -1
					} else {
						if doMD {
							b, err := refBase(rp)
							if err != nil {
								return err
							}
							w.md = append(w.md, b)
						}
						nm++
						md = 0
					}
				}
			}
			if ser[dsQS].on {
				setQual(pos, ser[dsQS].take(1))
			}
			push(cMatch, 1)
			sp++
			rp++
		case 'q':
			if ser[dsQQ].on {
				setQual(pos, ser[dsQQ].array())
			}
			push(cMatch, 0)
		case 'Q':
			if ser[dsQS].on {
				setQual(pos, ser[dsQS].take(1))
			}
		default:
			return errCramData
		}
		if s.core.bad {
			return errCramData
		}
	}
	if sp < rlen { // the rest matches
		n := rlen - sp
		if err := match(sp, rp, n); err != nil {
			return err
		}
		push(cMatch, n)
		rp += n
	}
	if oplen > 0 {
		w.cig = append(w.cig, uint32(oplen)<<4|op)
	}
	if rp > math.MaxInt32 {
		return errCramData
	}
	x.end = max(int32(rp), x.pos)
	x.mq = byte(ser[dsMQ].int())
	if cf&1 != 0 {
		if err := s.quals(x, cf, x.len); err != nil {
			return err
		}
	}
	if doMD {
		w.aux = append(w.aux, 'M', 'D', 'Z')
		w.aux = append(w.aux, w.md...)
		if md >= 0 {
			w.aux = strconv.AppendInt(w.aux, md, 10)
		}
		w.aux = append(w.aux, 0)
	}
	if doNM {
		v := uint32(nm)
		switch {
		case v <= 0xff:
			w.aux = append(w.aux, 'N', 'M', 'C', byte(v))
		case v <= 0xffff:
			w.aux = append(w.aux, 'N', 'M', 'S', byte(v), byte(v>>8))
		default:
			w.aux = binary.LittleEndian.AppendUint32(append(w.aux, 'N', 'M', 'I'), v)
		}
	}
	return nil
}

// mates derives what templates with several records in the slice do not
// store: flags and position of the mate and TLEN.
func (s *cramSliceDec) mates() error {
	recs := s.w.recs
	for i := range recs {
		if recs[i].mate < 0 || recs[i].done {
			continue
		}
		// the chain of the template: every record points to the next
		left, right := recs[i].pos, recs[i].end
		nl, nr := 0, 0 // records that begin at left, end at right
		tid := recs[i].tid
		for j := int32(i); ; {
			y := &recs[j]
			if y.done {
				return errCramData
			}
			y.done = true
			if y.pos < left {
				left, nl = y.pos, 1
			} else if y.pos == left {
				nl++
			}
			if y.end > right {
				right, nr = y.end, 1
			} else if y.end == right {
				nr++
			}
			if y.tid != tid {
				tid = -1
			}
			if y.mate < 0 {
				y.mate = int32(i)
				break
			}
			if y.mate <= j {
				return errCramData
			}
			j = y.mate
		}
		tlen := int32(0) // of the records after the first
		if tid != -1 {
			tlen = right - left + 1
		}
		for j := int32(i); ; {
			y := &recs[j]
			m := &recs[y.mate]
			t := tlen
			if j == int32(i) {
				t = -tlen
				if y.pos == left && (y.end < right || nl <= 1 || nr > 1 && y.flag&fRead1 != 0) {
					t, tlen = tlen, -tlen
				}
			}
			y.matePos, y.mateTid = m.pos, m.tid
			y.flag |= fPaired
			if m.flag&fUnmapped != 0 {
				y.flag |= fMateUnmap
				t = 0
			}
			if y.flag&fUnmapped != 0 {
				t = 0
			}
			if m.flag&fReverse != 0 {
				y.flag |= fMateRev
			}
			if !y.hasTlen {
				y.tlen = t
			}
			if j = y.mate; j == int32(i) {
				break
			}
		}
	}
	return nil
}

// bam writes the records of the slice in BAM form.
func (s *cramSliceDec) bam(d *cramSliceData) (*cramSliceData, error) {
	w := s.w
	n := 0
	for i := range w.recs {
		x := &w.recs[i]
		n += 36 + 2 + int(x.name1-x.name0) + 4*int(x.cig1-x.cig0) + int(x.aux1-x.aux0)
		if x.nameAt > 0 && s.mateNear(i) {
			n += 40 // it may be longer
		}
		if s.need&(cnSeq|cnQual) != 0 {
			n += int(x.len) + int(x.len+1)/2
		}
		if x.rg >= 0 {
			n += 4 + len(s.c.rg[x.rg])
		}
	}
	if d == nil {
		d = new(cramSliceData)
	}
	if cap(d.mem) < n {
		d.mem = make([]byte, 0, n+n/8)
	}
	b := d.mem[:0]
	d.at = slices.Grow(d.at[:0], len(w.recs)+1)
	qs := w.ser[dsQS].buf // not nil if there are records with inBlock
	le := binary.LittleEndian
	withSeq := s.need&(cnSeq|cnQual) != 0
	for i := range w.recs {
		x := &w.recs[i]
		d.at = append(d.at, int32(len(b)))
		p := len(b)
		if cap(b)-p < 36 {
			b = slices.Grow(b, 36)
		}
		b = b[:p+36] // filled at the end
		if s.need&cnName == 0 && (s.need&cnPair == 0 || !s.mateNear(i)) {
			b = append(b, '*')
		} else {
			var ok bool
			if b, ok = s.appendName(b, x); !ok && x.mate >= 0 { // lossy names: the mate's
				b, ok = s.appendName(b, &w.recs[x.mate])
			}
			if !ok { // or a number
				j := i
				if x.mate >= 0 {
					j = min(j, int(x.mate))
				}
				b = append(b, s.c.prefix[:min(len(s.c.prefix), 254-21)]...)
				b = append(b, ':')
				b = strconv.AppendInt(b, s.counter+int64(j)+1, 10)
			}
		}
		b = append(b, 0)
		lname := len(b) - p - 36
		if lname > 255 {
			return nil, errCramData
		}
		cig := w.cig[x.cig0:x.cig1]
		ncig := len(cig)
		if ncig > 0xffff { // as in BAM: the CIGAR goes into the CG tag
			ncig = 2
			lseq := uint32(0)
			if withSeq {
				lseq = uint32(x.len)
			}
			b = le.AppendUint32(b, lseq<<4|cSoft)
			b = le.AppendUint32(b, uint32(x.end-x.pos+1)<<4|cRefSkip)
		} else {
			for _, v := range cig {
				b = le.AppendUint32(b, v)
			}
		}
		lseq := 0
		if withSeq {
			lseq = int(x.len)
			if s.need&cnSeq != 0 {
				seq := w.seq[x.seq0 : int(x.seq0)+lseq]
				k := 0
				for ; k+1 < len(seq); k += 2 {
					b = append(b, nt16[seq[k]]<<4|nt16[seq[k+1]])
				}
				if k < len(seq) {
					b = append(b, nt16[seq[k]]<<4)
				}
			} else {
				b = appendFF(b, (lseq+1)/2)
			}
			switch {
			case s.need&cnQual == 0:
				b = appendFF(b, lseq)
			case x.inBlock:
				b = append(b, qs.b[x.qual0:int(x.qual0)+lseq]...)
			default:
				b = append(b, w.qual[x.qual0:int(x.qual0)+lseq]...)
			}
		}
		b = append(b, w.aux[x.aux0:x.aux1]...)
		if x.rg >= 0 && s.need.tag('R', 'G') {
			b = append(append(append(b, 'R', 'G', 'Z'), s.c.rg[x.rg]...), 0)
		}
		if ncig != len(cig) {
			b = le.AppendUint32(append(b, 'C', 'G', 'B', 'I'), uint32(len(cig)))
			for _, v := range cig {
				b = le.AppendUint32(b, v)
			}
		}
		h := (*[36]byte)(b[p:])
		beg, end := int64(x.pos)-1, int64(x.end)
		if x.flag&fUnmapped != 0 || end <= beg {
			end = beg + 1
		}
		le.PutUint32(h[0:], uint32(len(b)-p-4))
		le.PutUint32(h[4:], uint32(x.tid))
		le.PutUint32(h[8:], uint32(x.pos-1))
		h[12], h[13] = byte(lname), x.mq
		bin := 0
		if beg < 1<<29 && beg >= 0 {
			bin = int(reg2bin(beg, min(end, 1<<29), 14, 5))
		} else if beg < 0 {
			bin = 4680
		}
		le.PutUint16(h[14:], uint16(bin))
		le.PutUint16(h[16:], uint16(ncig))
		le.PutUint16(h[18:], x.flag)
		le.PutUint32(h[20:], uint32(lseq))
		le.PutUint32(h[24:], uint32(x.mateTid))
		le.PutUint32(h[28:], uint32(x.matePos-1))
		le.PutUint32(h[32:], uint32(x.tlen))
		if len(b) > math.MaxInt32 {
			return nil, errCramData
		}
	}
	d.at = append(d.at, int32(len(b)))
	d.mem = b
	return d, nil
}

// nt16 maps a base to its code in BAM.
var nt16 = func() (t [256]byte) {
	for i := range t {
		t[i] = 15
	}
	for i := 0; i < 16; i++ {
		t[seqLetters[i]] = byte(i)
		t[seqLetters[i]|0x20] = byte(i)
	}
	t['='] = 0
	return
}()

// ---------------------------------------------------------------- reference

// inputRef is the reference for CRAM input: the one given with -r, or the one
// set in the viewer.
var (
	inputRef     atomic.Pointer[Fasta]
	inputRefPath string // -r; opened with the first CRAM file
)

// addRefFlag adds -r to the commands that use a reference only to read CRAM.
func addRefFlag(fs *flag.FlagSet) {
	fs.StringVar(&inputRefPath, "r", "", "输入为 CRAM 时的参考基因组 FASTA（比对时用的那个，程序核对 MD5）。只有用到序列的步骤需要：-minid、证据、记录摘要")
}

var inputRefMu sync.Mutex // several files may be opened at a time

// refOption is the option -r of a command line that reads this file, with a
// space before it; it is empty for a BAM file.
func (bf *BamFile) refOption() string {
	if fa := inputRef.Load(); fa != nil && bf.cram != nil {
		return " -r " + shellQuote(fa.Path)
	}
	return ""
}

func openInputRef() error {
	inputRefMu.Lock()
	defer inputRefMu.Unlock()
	if inputRefPath == "" || inputRef.Load() != nil {
		return nil
	}
	fa, err := OpenFasta(inputRefPath)
	if err != nil {
		return fmt.Errorf("无法打开参考基因组: %w", err)
	}
	inputRef.Store(fa)
	return nil
}

// cramRef finds the reference sequences of a CRAM file: in the FASTA file
// given by the user, in the one the header names (UR), or in the local cache
// that samtools keeps (REF_CACHE, REF_PATH). Nothing is downloaded.
type cramRef struct {
	mu   sync.Mutex
	c    *cramFile
	fa   *Fasta // given by the user, or nil
	ur   map[string]*Fasta
	seqs map[int32]*cramRefSeq
}

type cramRefSeq struct {
	name   string
	length int64
	m5     string
	from   string // file it comes from
	fetch  func(beg, end int64) ([]byte, error)
	once   sync.Once // whole-sequence checksum
	err    error
}

// refWindow is the piece of the reference a slice is decoded with.
type refWindow struct {
	usable bool
	fixed  bool // embedded in the file
	c      *cramFile
	tid    int32
	beg    int64
	b      []byte
}

// at returns the n reference bases from the 0-based position beg on; the
// caller has clipped n to the end of the sequence.
func (w *refWindow) at(tid int32, beg, n int64) ([]byte, error) {
	if n <= 0 {
		return nil, nil
	}
	if tid == w.tid && beg >= w.beg && beg+n <= w.beg+int64(len(w.b)) {
		return w.b[beg-w.beg : beg-w.beg+n], nil
	}
	if w.fixed {
		return nil, errors.New("CRAM 切片里的参考序列太短")
	}
	q, err := w.c.refSeq(tid)
	if err != nil {
		return nil, err
	}
	if err := q.verify(); err != nil {
		return nil, err
	}
	b, err := q.fetch(beg, min(max(beg+n, beg+64<<10), q.length))
	if err != nil {
		return nil, err
	}
	w.tid, w.beg, w.b = tid, beg, b
	if int64(len(b)) < n {
		return nil, fmt.Errorf("参考序列 %s 在 %d 处结束", q.name, beg+int64(len(b)))
	}
	return b[:n], nil
}

// openRef prepares the reference for the slice and checks it.
func (s *cramSliceDec) openRef() error {
	s.win = refWindow{c: s.c, tid: -1}
	zero := s.md5 == [16]byte{}
	if s.tid >= 0 && s.embedded >= 0 {
		b := s.blocks[s.embedded]
		if b == nil {
			return errCramData
		}
		d, err := b.data(s.c, &s.w.mem)
		if err != nil {
			return err
		}
		if int64(len(d)) < int64(s.span) {
			return errors.New("CRAM 切片里的参考序列太短")
		}
		if !zero && md5.Sum(d) != s.md5 {
			return fmt.Errorf("%w（内嵌参考序列的 MD5 不符）", errCramData)
		}
		s.win.usable, s.win.fixed, s.win.tid, s.win.beg, s.win.b = true, true, s.tid, int64(s.start)-1, d
		return nil
	}
	if !s.h.comp.needRef || s.tid == -1 {
		return nil
	}
	s.win.usable = true
	if s.tid < 0 {
		return nil // several sequences: read and checked when they are used
	}
	q, err := s.c.refSeq(s.tid)
	if err != nil {
		return err
	}
	beg := max(int64(s.start)-1, 0)
	end := min(int64(s.start)-1+int64(s.span), q.length)
	if zero || end-beg > 8<<20 && q.m5 != "" {
		return q.verify() // no checksum here, or few reads far apart: check the whole sequence once
	}
	b, err := q.fetch(beg, max(end, beg))
	if err != nil {
		return err
	}
	if sum := md5.Sum(b); sum != s.md5 {
		return &cramRefError{fmt.Sprintf("参考序列与 CRAM 不符：%s:%d-%d 的 MD5 是 %s，CRAM 记录的是 %s（参考取自 %s）。请给出比对时使用的参考",
			q.name, beg+1, end, hex.EncodeToString(sum[:]), hex.EncodeToString(s.md5[:]), q.from)}
	}
	s.win.tid, s.win.beg, s.win.b = s.tid, beg, b
	return nil
}

// cramRefError is an error about the reference, not about the file.
type cramRefError struct{ s string }

func (e *cramRefError) Error() string { return e.s }

// verify checks the MD5 of the whole sequence once.
func (q *cramRefSeq) verify() error {
	q.once.Do(func() {
		if q.m5 == "" {
			fmt.Fprintf(os.Stderr, "注意: CRAM 里没有 %s 的 MD5，无法核对参考序列（取自 %s）\n", q.name, q.from)
			return
		}
		h := md5.New()
		for p := int64(0); p < q.length; p += 4 << 20 {
			b, err := q.fetch(p, min(p+4<<20, q.length))
			if err != nil {
				q.err = err
				return
			}
			h.Write(b)
		}
		if sum := hex.EncodeToString(h.Sum(nil)); sum != q.m5 {
			q.err = &cramRefError{fmt.Sprintf("参考序列与 CRAM 不符：%s 的 MD5 是 %s，CRAM 头部记录的是 %s（参考取自 %s）。请给出比对时使用的参考", q.name, sum, q.m5, q.from)}
		}
	})
	return q.err
}

// refSeq finds a reference sequence.
func (c *cramFile) refSeq(tid int32) (*cramRefSeq, error) {
	fa := inputRef.Load()
	c.mu.Lock()
	if c.ref == nil || c.ref.fa != fa {
		c.ref = &cramRef{c: c, fa: fa, seqs: map[int32]*cramRefSeq{}, ur: map[string]*Fasta{}}
	}
	r := c.ref
	c.mu.Unlock()
	r.mu.Lock()
	defer r.mu.Unlock()
	if q := r.seqs[tid]; q != nil {
		return q, nil
	}
	q, err := r.find(tid)
	if err != nil {
		return nil, err
	}
	r.seqs[tid] = q
	return q, nil
}

func (r *cramRef) find(tid int32) (*cramRefSeq, error) {
	bf := r.c.bf
	rf := bf.Refs[tid]
	m5, ur := bf.sqTags(rf.Name)
	q := &cramRefSeq{name: rf.Name, length: rf.Len, m5: m5}
	fasta := func(fa *Fasta) error {
		e, ok := fa.lookup(rf.Name)
		if !ok {
			return &cramRefError{fmt.Sprintf("参考文件 %s 里没有序列 %s，而 CRAM 需要它", fa.Path, rf.Name)}
		}
		if e.length != rf.Len {
			return &cramRefError{fmt.Sprintf("参考序列与 CRAM 不符：%s 在 %s 里长 %d，CRAM 头部记录的是 %d。请给出比对时使用的参考", rf.Name, fa.Path, e.length, rf.Len)}
		}
		q.from = fa.Path
		q.fetch = func(beg, end int64) ([]byte, error) {
			b := fa.Fetch(rf.Name, beg, end, nil)
			if int64(len(b)) != end-beg {
				return nil, &cramRefError{fmt.Sprintf("读取参考序列 %s:%d-%d 失败（%s）", rf.Name, beg+1, end, fa.Path)}
			}
			upper(b)
			return b, nil
		}
		return nil
	}
	if r.fa != nil {
		return q, fasta(r.fa)
	}
	if p := strings.TrimPrefix(ur, "file://"); p != "" && !strings.Contains(p, "://") {
		fa := r.ur[p]
		if fa == nil {
			if x, err := OpenFasta(p); err == nil {
				fa = x
				r.ur[p] = fa
			}
		}
		if fa != nil && fasta(fa) == nil {
			return q, nil
		}
	}
	if m5 != "" {
		for _, p := range refCachePaths(m5) {
			f, err := os.Open(p)
			if err != nil {
				continue
			}
			if st, err := f.Stat(); err != nil || st.Size() != rf.Len {
				f.Close()
				continue
			}
			q.from = p
			q.fetch = func(beg, end int64) ([]byte, error) {
				b := make([]byte, end-beg)
				if _, err := f.ReadAt(b, beg); err != nil && (err != io.EOF || end > rf.Len) {
					return nil, err
				}
				upper(b)
				return b, nil
			}
			return q, nil
		}
	}
	return nil, &cramRefError{bf.Name + ": CRAM 只存了 reads 与参考序列的差别，这一步需要参考序列 " + rf.Name +
		"。请指定比对时使用的参考基因组（命令行 -r 参考.fa，界面里「参考基因组」），程序会核对 MD5"}
}

func upper(b []byte) {
	for i, x := range b {
		if x >= 'a' && x <= 'z' {
			b[i] = x - 32
		}
	}
}

// refCachePaths lists where samtools keeps a sequence with this MD5.
func refCachePaths(m5 string) (out []string) {
	expand := func(t string) string {
		rest := m5
		var b strings.Builder
		for i := 0; i < len(t); i++ {
			if t[i] != '%' || i+1 >= len(t) {
				b.WriteByte(t[i])
				continue
			}
			j := i + 1
			n := 0
			for j < len(t) && t[j] >= '0' && t[j] <= '9' {
				n = 10*n + int(t[j]-'0')
				j++
			}
			if j < len(t) && t[j] == 's' {
				if n == 0 || n > len(rest) {
					n = len(rest)
				}
				b.WriteString(rest[:n])
				rest = rest[n:]
				i = j
			} else {
				b.WriteByte('%')
			}
		}
		if rest == m5 { // a plain directory
			return filepath.Join(b.String(), m5)
		}
		return b.String()
	}
	var dirs []string
	dirs = append(dirs, os.Getenv("REF_CACHE"))
	dirs = append(dirs, filepath.SplitList(os.Getenv("REF_PATH"))...)
	if d := os.Getenv("XDG_CACHE_HOME"); d != "" {
		dirs = append(dirs, filepath.Join(d, "hts-ref", "%2s", "%2s", "%s"))
	}
	if d, err := os.UserHomeDir(); err == nil {
		dirs = append(dirs, filepath.Join(d, ".cache", "hts-ref", "%2s", "%2s", "%s"))
	}
	for _, d := range dirs {
		if d != "" && !strings.Contains(d, "://") {
			out = append(out, expand(d))
		}
	}
	return out
}

// sqTags returns the M5 and UR fields of a reference sequence.
func (bf *BamFile) sqTags(name string) (m5, ur string) {
	for _, line := range strings.Split(bf.Header, "\n") {
		if !strings.HasPrefix(line, "@SQ\t") {
			continue
		}
		var sn, m, u string
		for _, f := range strings.Split(strings.TrimRight(line, "\r"), "\t")[1:] {
			switch {
			case strings.HasPrefix(f, "SN:"):
				sn = f[3:]
			case strings.HasPrefix(f, "M5:"):
				m = strings.ToLower(f[3:])
			case strings.HasPrefix(f, "UR:"):
				u = f[3:]
			}
		}
		if sn == name {
			return m, u
		}
	}
	return "", ""
}
