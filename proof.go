package main

// An index can list everything that is in a file and still be wrong about
// where it belongs: that of another file whose blocks have the same sizes, or
// one with a damaged number. A query then leads past the reads it is about,
// and the depth there would be too low without a message.
//
// The file itself can tell, because it is sorted. A task has read every
// record that begins in its stretch of the reference if it began to read
// before the first of them and went on without a gap to one behind the last.
// It sees that anyway while it goes through its chunks. The next task goes on
// at the record where this one stopped, and a read that reaches from one task
// into the next must be in the chunks of both. So for a whole sequence
// nothing has to be read twice to prove that no read is missing. Where a
// region begins, the record before the first one is looked at as well; mostly
// that is in the same block.
//
// This leaves the reads that begin before a region and reach into it. The
// nearest ones are checked: the index has to lead to all alignments that are
// in front of the first one in its block. For others it has to be consistent
// in itself (checkBai). checkAll compares an index with every record of the
// file.
//
// A CRAM index consists of the ranges in the headers of the slices. These are
// compared for every slice that is read, and for those around a region.

import (
	"cmp"
	"errors"
	"fmt"
	"io"
	"math"
	"slices"
	"sort"
	"sync"
	"sync/atomic"
)

// wrongIndex is the error of a run that found reads to which the index of a
// file does not lead. The run has to be repeated with another index.
type wrongIndex struct {
	bf    *BamFile
	ix    *Index
	at    string // where such a read is
	spans bool   // CRAM: the headers of the slices are wrong as well
}

func (e *wrongIndex) Error() string {
	return "索引与文件的内容对不上（" + e.at + "）"
}

// point names a position of a reference sequence (pos is 0-based).
func (bf *BamFile) point(tid int32, pos int64) string {
	if tid < 0 || int(tid) >= len(bf.Refs) {
		return "未比对的 reads"
	}
	return bf.Refs[tid].Name + ":" + fmtIntG(float64(max(pos, 0)+1)) + " 的 reads 不在索引所指的位置"
}

// noRecord is for an index that leads to a place where no record begins.
func (bf *BamFile) noRecord(voff uint64) error {
	return &wrongIndex{bf: bf, at: fmt.Sprintf("所指的位置 %d:%d 不是一条记录的开始", voff>>16, voff&0xffff)}
}

// place is where a record begins: in the file and on the reference.
type place struct {
	voff uint64
	pos  int64
	tid  int32 // -1: a read without a position, or the end of the file
	flag uint16
}

var fileEnd = place{voff: ^uint64(0), tid: -1, pos: -1}

// before tells whether a record comes before position pos of a sequence in a
// sorted file.
func (a place) before(tid int32, pos int64) bool {
	return a.tid >= 0 && (a.tid < tid || a.tid == tid && a.pos < pos)
}

func (a place) aligned() bool { return a.tid >= 0 && a.flag&fUnmapped == 0 }

// recHead is what a record needs for its place: its length and the fields up
// to the flag.
const recHead = 20

func placeAt(b []byte, voff uint64) place {
	h := (*[recHead]byte)(b)
	return place{voff: voff, tid: int32(le32(h[4:])), pos: int64(int32(le32(h[8:]))), flag: le16(h[18:])}
}

// isRecord tells whether a record may begin at b, as far as b goes.
func isRecord(b []byte, refs int) bool {
	if len(b) < 36 {
		return true
	}
	bs, tid, pos, name, ncig, lseq := int(int32(le32(b))), int(int32(le32(b[4:]))), int32(le32(b[8:])), int(b[12]), int(le16(b[16:])), int(int32(le32(b[20:])))
	if bs < 32 || tid < -1 || tid >= refs || pos < -1 || name == 0 || lseq < 0 || 32+name+4*ncig+(lseq+1)/2+lseq > bs {
		return false
	}
	return len(b) < 36+name || b[35+name] == 0
}

// lastRecord returns where the record begins that ends at the end of b, or
// -1.
func lastRecord(b []byte, refs int) int {
	for o := len(b) - 36; o >= 0; o-- {
		if int(int32(le32(b[o:]))) == len(b)-o-4 && isRecord(b[o:], refs) {
			return o
		}
	}
	return -1
}

// edge is what a reader notes at the two ends of a chunk, see batches.
type edge struct {
	on, look bool   // look: also at the records in front of the first one, in its block
	lead     *leads // if the index has to lead to these
	edgeSeen
}

type edgeSeen struct {
	begun                                 bool
	first, next, prev                     place // the first record, the first that was not used, the one before the first
	missed                                place // in front of the first one: the index does not lead to it
	hasFirst, hasNext, hasPrev, hasMissed bool
}

var errNoRecord = errors.New("这里不是一条记录的开始")

// begin is called with the first record of a chunk at mem[p:n]; its block
// begins at lo.
func (e *edge) begin(r *recordReader, mem []byte, lo, p, n int) error {
	e.begun = true
	if e.hasFirst = p+recHead <= n; e.hasFirst {
		e.first = placeAt(mem[p:], r.voffset(p))
	}
	if !e.look {
		return nil
	}
	refs := len(r.file.Refs)
	if !isRecord(mem[p:n], refs) {
		return errNoRecord
	}
	if lo == p {
		return nil
	}
	at := func(q int) place { return placeAt(mem[q:], uint64(r.blks[0].coff)<<16|uint64(q-lo)) }
	q := lo                                             // most programs begin blocks with a record
	if uint64(r.blks[0].coff) == r.file.FirstVoff>>16 { // behind the header
		q += int(r.file.FirstVoff & 0xffff)
	}
	last, missed := -1, -1
	for q < p {
		x, _ := recordAt(mem, q, p)
		if x == 0 {
			break
		}
		if e.lead != nil && missed < 0 && !e.lead.record(mem[q+4:x], uint64(r.blks[0].coff)<<16|uint64(q-lo)) {
			missed = q
		}
		last, q = q, x
	}
	if q == p {
		if e.hasMissed = missed >= 0; e.hasMissed {
			e.missed = at(missed)
		}
	} else if last = lastRecord(mem[lo:p], refs); last >= 0 {
		last += lo
	}
	if e.hasPrev = last >= 0; e.hasPrev {
		e.prev = at(last)
	}
	return nil
}

// end is called with the first record that was not used at mem[p:n].
func (e *edge) end(r *recordReader, mem []byte, p, n int) {
	if e.hasNext = p+recHead <= n; e.hasNext {
		e.next = placeAt(mem[p:], r.voffset(p))
	}
}

// proof is about one task: that the index leads to every read that begins in
// [ts, te) of a sequence.
type proof struct {
	bf     *BamFile
	find   *finder
	tid    int32
	ts, te int64
	chunks []Chunk
	after  *proof // the task that goes on at te
	lead   bool   // no task before this one ends at ts
	trust  bool   // the index is known to be right

	from   place // the reading was without a gap from here
	next   place // to here: the first record that begins at te or later
	ended  bool  // next is known
	late   place // a read that counts beyond te and is not in the chunks of after
	isLate bool
	other  bool // the task got its reads from somewhere else
}

// prove plans the proofs of the tasks of a file, which are in the order of
// the file.
func (bf *BamFile) prove(ps []*proof) {
	f := bf.finder()
	trust := f.ix.own && (bf.cram == nil || f.ix.exact)
	for i, p := range ps {
		p.bf, p.find, p.trust, p.lead = bf, f, trust, true
		if i == 0 {
			continue
		}
		q := ps[i-1]
		if q.tid == p.tid && q.te == p.ts {
			p.lead, q.after = false, p
		} else if q.tid == p.tid-1 && p.ts == 0 && q.te >= bf.Refs[q.tid].Len {
			p.lead = false
		}
	}
}

// proveTasks plans the proofs of the tasks of a file, which are in its order.
func (bf *BamFile) proveTasks(ts []*task) {
	ps := make([]*proof, len(ts))
	for i, t := range ts {
		ps[i] = &proof{tid: int32(t.seg.Tid), ts: t.ts, te: t.te, chunks: t.chunks}
		t.proof = ps[i]
	}
	bf.prove(ps)
}

// limit is the end, counted from ts, up to which nobody has to be told of a
// read, see reaches.
func (p *proof) limit() int64 {
	if p == nil || p.trust || p.after == nil {
		return math.MaxInt64
	}
	return p.te - p.ts
}

// reaches is called for a read that counts beyond te.
func (p *proof) reaches(voff uint64) {
	if p.isLate {
		return
	}
	for _, c := range p.after.chunks {
		if voff >= c.Beg && voff < c.End {
			return
		}
	}
	p.late, p.isLate = place{voff: voff, tid: p.tid, pos: p.te}, true
}

func (p *proof) wrong(at place) error {
	return &wrongIndex{bf: p.bf, at: p.bf.point(at.tid, at.pos), spans: p.bf.cram != nil}
}

// blame says which index an error is about.
func (p *proof) blame(err error) error {
	var w *wrongIndex
	if errors.As(err, &w) && w.ix == nil && p.find != nil {
		w.ix = p.find.ix
	}
	return err
}

// read goes through the chunks of a task. scan reads one and sets stop when
// it has come to a record behind the task.
func (r *recordReader) read(p *proof, stop *bool, scan func(beg, end uint64) error) error {
	if p.bf.cram != nil {
		return p.blame(r.readCram(p, stop, scan))
	}
	return p.blame(r.readBam(p, stop, scan))
}

func (r *recordReader) readBam(p *proof, stop *bool, scan func(beg, end uint64) error) error {
	e, q := &r.edge, r.prober(p.bf)
	*e = edge{on: true, look: !p.trust}
	if !p.trust && p.lead {
		e.lead = q.leads(p.find.ix)
	}
	defer func() { e.on = false }()
	var x place    // the first record behind the chunks read so far
	known := false // x
	var err error
	for j, c := range p.chunks {
		if j > 0 {
			if !known {
				if x, err = q.at(p.chunks[j-1].End); err != nil {
					return err
				}
			}
			if known = true; !x.before(p.tid, p.te) {
				p.ended = true
				break
			}
			if !p.trust && !x.before(p.tid, p.ts) { // it begins in the stretch, and no chunk has it
				if x, err = p.unread(q, x, c.Beg); err != nil {
					return err
				}
				if !x.before(p.tid, p.te) {
					p.ended = true
					break
				}
			}
		}
		e.edgeSeen = edgeSeen{}
		if err := scan(c.Beg, c.End); err != nil {
			if !p.trust && (errors.Is(err, errNoRecord) || !e.begun && (errors.Is(err, errNotBGZF) || errors.Is(err, io.ErrUnexpectedEOF))) {
				return p.bf.noRecord(c.Beg)
			}
			return err
		}
		if !p.trust {
			first := e.first
			if !e.hasFirst {
				if first, err = q.at(c.Beg); err != nil {
					return err
				}
			}
			if e.hasMissed {
				return p.wrong(e.missed)
			}
			if j == 0 || first.before(p.tid, p.ts) {
				p.from = first // what is in front of it does not matter
			} else if x.before(p.tid, p.ts) { // there is a gap, and ts is in it
				if p.from = first; first.before(p.tid, p.te) {
					if err := p.front(q, first); err != nil {
						return err
					}
				}
			}
		}
		if x, known = e.next, e.hasNext; *stop {
			p.ended = true
			break
		}
	}
	if p.trust {
		return nil
	}
	if len(p.chunks) > 0 && !p.ended { // the chunks end before the task does
		if !known {
			if x, err = q.at(p.chunks[len(p.chunks)-1].End); err != nil {
				return err
			}
		}
		if !x.before(p.tid, p.ts) {
			if x, err = p.unread(q, x, fileEnd.voff); err != nil {
				return err
			}
			p.ended = true
		}
	}
	p.next = x
	if !p.lead { // settle does the rest
		return nil
	}
	if p.ended && p.from.before(p.tid, p.te) {
		if p.from.before(p.tid, p.ts) {
			return nil
		}
		return p.front(q, p.from)
	}
	// no read begins here, as far as the index knows
	h, err := p.find.hole(q, p.tid, p.ts)
	if err != nil {
		return err
	}
	p.next, err = p.unread(q, h.next, fileEnd.voff)
	p.ended = true
	return err
}

// front makes sure that no read of the task lies in front of the first one
// that was read, which begins at ts or later.
func (p *proof) front(q *prober, first place) error {
	prev, ok := place{}, false
	if e := q.edge; e != nil && e.hasPrev && e.hasFirst && e.first.voff == first.voff {
		prev, ok = e.prev, true
	}
	for at := first.voff; ; {
		if !ok {
			var err error
			if prev, ok, err = q.before(at); err != nil {
				return err
			} else if !ok {
				return nil // the first record of the file
			}
		}
		if prev.before(p.tid, p.ts) {
			return nil
		}
		if prev.aligned() {
			return p.wrong(prev)
		}
		at, ok = prev.voff, false // some indexes leave out reads that are not aligned
	}
}

// unread looks at the records from x on that were not read, up to virtual
// offset end or to the first one behind the task, which it returns: they must
// not be alignments.
func (p *proof) unread(q *prober, x place, end uint64) (place, error) {
	for x.voff < end && x.before(p.tid, p.te) {
		if x.aligned() {
			return x, p.wrong(x)
		}
		var err error
		if _, x, err = q.record(x.voff); err != nil {
			return x, err
		}
	}
	return x, nil
}

// settle completes the proof of a task that goes on where the one before,
// prev, ended. It is called in the order of the tasks.
func (p *proof) settle(prev *proof) error { return p.blame(p.goOn(prev)) }

func (p *proof) goOn(prev *proof) error {
	if prev != nil && prev.after == p && prev.isLate {
		return p.wrong(prev.late)
	}
	if p.trust || p.other || p.lead || p.bf.cram != nil {
		return nil
	}
	q := &prober{bf: p.bf}
	at := prev.next                           // the first record that begins at ts or later
	if prev.other || at.before(p.tid, p.ts) { // or behind the end of the sequence before
		h, err := p.find.hole(q, p.tid, p.ts)
		if err != nil {
			return err
		}
		at = h.next
	}
	var err error
	switch {
	case !at.before(p.tid, p.te): // no read begins here
		p.next = at
	case p.ended && p.from.before(p.tid, p.te):
		if at.voff < p.from.voff {
			_, err = p.unread(q, at, p.from.voff)
		}
	default:
		p.next, err = p.unread(q, at, fileEnd.voff)
	}
	p.ended = true
	return err
}

// settleAll completes the proofs of the tasks of a file that are done.
func settleAll(ts []*task, bf *BamFile) error {
	var last *proof
	for _, t := range ts {
		if t.proof == nil || t.file != bf {
			continue
		}
		if err := t.proof.settle(last); err != nil {
			return err
		}
		last = t.proof
	}
	return nil
}

// none is for a task without chunks: the file has to agree.
func (w *worker) none(p *proof) error {
	if p == nil || p.trust || !p.lead {
		return nil
	}
	w.attach(p.bf)
	stop := false
	return w.rr.read(p, &stop, nil)
}

// ---------------------------------------------------------------- looking

// prober looks at single records.
type prober struct {
	bf   *BamFile
	edge *edge // of the reader it belongs to
	lead *leads
	z    inflater
	raw  []byte
	blks [2]probeBlock // read last
	last int
}

type probeBlock struct {
	coff, next int64
	data       []byte
}

func (r *recordReader) prober(bf *BamFile) *prober {
	if r.probe == nil {
		r.probe = &prober{edge: &r.edge}
	}
	if q := r.probe; q.bf != bf {
		q.bf = bf
		for i := range q.blks {
			q.blks[i].coff = -1
		}
	}
	return r.probe
}

func (q *prober) leads(ix *Index) *leads {
	if q.lead == nil || q.lead.ix != ix {
		q.lead = newLeads(ix)
	}
	return q.lead
}

// block returns a decompressed block; nil at the end of the file. It is valid
// until two others have been read.
func (q *prober) block(coff int64) (*probeBlock, error) {
	for i := range q.blks {
		if b := &q.blks[i]; b.data != nil && b.coff == coff {
			q.last = i
			return b, nil
		}
	}
	if coff >= q.bf.Size {
		return nil, nil
	}
	if q.raw == nil {
		q.raw = make([]byte, bgzfMaxBlock+inSlack)
	}
	n, err := q.bf.f.ReadAt(q.raw[:min(bgzfMaxBlock, q.bf.Size-coff)], coff)
	if err != nil && err != io.EOF {
		return nil, err
	}
	bsize, hlen, err := bgzfHeader(q.raw[:n])
	if err != nil || bsize > n {
		return nil, q.bf.noRecord(uint64(coff) << 16)
	}
	q.last ^= 1
	b := &q.blks[q.last]
	b.coff, b.next = -1, coff+int64(bsize)
	if b.data == nil {
		b.data = make([]byte, 0, bgzfMaxBlock)
	}
	if b.data, err = q.z.inflateBlock(q.raw[:bsize], hlen, b.data[:0], true); err != nil {
		return nil, fmt.Errorf("解压 BGZF 块 @%d 失败: %w", coff, err)
	}
	b.coff = coff
	return b, nil
}

// bytes returns n bytes of the data from a virtual offset on, or fewer at the
// end of the file, and where they begin.
func (q *prober) bytes(voff uint64, n int) (b []byte, beg uint64, err error) {
	coff, u := int64(voff>>16), int(voff&0xffff)
	for beg = fileEnd.voff; len(b) < n; {
		k, err := q.block(coff)
		if err != nil {
			return nil, 0, err
		}
		if k == nil {
			break
		}
		if u > len(k.data) {
			return nil, 0, q.bf.noRecord(voff)
		}
		if u < len(k.data) {
			if beg == fileEnd.voff {
				beg = uint64(coff)<<16 | uint64(u)
			}
			b = append(slices.Clip(b), k.data[u:min(u+n-len(b), len(k.data))]...)
		}
		coff, u = k.next, 0
	}
	return b, beg, nil
}

// at returns the first record at a virtual offset or behind it.
func (q *prober) at(voff uint64) (place, error) {
	if voff>>16 >= uint64(q.bf.Size) {
		return fileEnd, nil
	}
	b, beg, err := q.bytes(voff, 36)
	if err != nil || len(b) == 0 {
		return fileEnd, err
	}
	if len(b) < 36 || !isRecord(b, len(q.bf.Refs)) {
		return fileEnd, q.bf.noRecord(voff)
	}
	return placeAt(b, beg), nil
}

// record returns the record at a virtual offset and the one behind it.
func (q *prober) record(voff uint64) (p, next place, err error) {
	b, beg, err := q.bytes(voff, 36)
	if err != nil || len(b) == 0 {
		return fileEnd, fileEnd, err
	}
	if len(b) < 36 || !isRecord(b, len(q.bf.Refs)) {
		return fileEnd, fileEnd, q.bf.noRecord(voff)
	}
	p = placeAt(b, beg)
	coff, u := int64(beg>>16), int(beg&0xffff)+4+int(le32(b))
	for {
		k, err := q.block(coff)
		if err != nil || k == nil {
			return p, fileEnd, err
		}
		if u < len(k.data) {
			next, err = q.at(uint64(coff)<<16 | uint64(u))
			return p, next, err
		}
		coff, u = k.next, u-len(k.data)
	}
}

// end returns where the alignment of a record ends.
func (q *prober) end(p place) (int64, error) {
	b, _, err := q.bytes(p.voff, 36)
	if err != nil || len(b) < 36 {
		return p.pos + 1, err
	}
	n := 36 + int(b[12]) + 4*int(le16(b[16:]))
	if le16(b[16:]) == 2 { // the CIGAR may be in a tag
		n = 4 + int(le32(b))
	}
	if b, _, err = q.bytes(p.voff, n); err != nil || len(b) < n {
		return p.pos + 1, err
	}
	return recordEnd(b[4:], p.pos), nil
}

// before returns the record in front of the one at a virtual offset; there is
// none (false) before the first of the file.
func (q *prober) before(voff uint64) (place, bool, error) {
	first := q.bf.FirstVoff
	if voff <= first {
		return place{}, false, nil
	}
	if voff == fileEnd.voff {
		voff = uint64(q.bf.Size) << 16
	}
	type part struct { // of a block
		coff     int64
		from, at int // in the block, in data
	}
	var data []byte
	var parts []part
	add := func(b *probeBlock, n int) { // puts its first n bytes in front
		from := 0
		if b.coff == int64(first>>16) { // the header is no record
			from = min(int(first&0xffff), n)
		}
		data = append(slices.Clone(b.data[from:n]), data...)
		for i := range parts {
			parts[i].at += n - from
		}
		parts = append([]part{{b.coff, from, 0}}, parts...)
	}
	coff := int64(voff >> 16)
	if u := int(voff & 0xffff); u > 0 {
		b, err := q.block(coff)
		if err != nil {
			return place{}, false, err
		}
		if b == nil || u > len(b.data) {
			return place{}, false, q.bf.noRecord(voff)
		}
		add(b, u)
	}
	for {
		if o := lastRecord(data, len(q.bf.Refs)); o >= 0 {
			i := sort.Search(len(parts), func(i int) bool { return parts[i].at > o }) - 1
			p, err := q.at(uint64(parts[i].coff)<<16 | uint64(parts[i].from+o-parts[i].at))
			return p, true, err
		}
		if coff <= int64(first>>16) && len(data) == 0 {
			return place{}, false, nil
		}
		if coff <= int64(first>>16) || len(data) > 1<<30 {
			return place{}, false, q.bf.noRecord(voff)
		}
		b, err := q.blockBefore(coff)
		if err != nil {
			return place{}, false, err
		}
		add(b, len(b.data))
		coff = b.coff
	}
}

// blockBefore returns the block that ends at a file offset.
func (q *prober) blockBefore(end int64) (*probeBlock, error) {
	b := make([]byte, min(end, bgzfMaxBlock))
	from := end - int64(len(b))
	if _, err := q.bf.f.ReadAt(b, from); err != nil && err != io.EOF {
		return nil, err
	}
	for o := len(b) - 26; o >= 0; o-- {
		if b[o] != 31 || b[o+1] != 139 || b[o+2] != 8 {
			continue
		}
		if size, _, err := bgzfHeader(b[o:]); err == nil && o+size == len(b) {
			if k, err := q.block(from + int64(o)); err == nil {
				return k, nil
			}
		}
	}
	return nil, q.bf.noRecord(uint64(end) << 16) // no block ends here
}

// reached tells whether the index leads to a record and to those in front of
// it in the same block, as far as they are alignments; if not, to which one.
func (q *prober) reached(ix *Index, p place) (bool, place, error) {
	l := q.leads(ix)
	if b, err := q.block(int64(p.voff >> 16)); err != nil {
		return false, p, err
	} else if b != nil {
		at, end := 0, int(p.voff&0xffff)
		if p.voff>>16 == q.bf.FirstVoff>>16 {
			at = int(q.bf.FirstVoff & 0xffff)
		}
		for at < end {
			x, _ := recordAt(b.data, at, end)
			if x == 0 {
				break // the block does not begin with a record
			}
			if voff := p.voff&^0xffff | uint64(at); !l.record(b.data[at+4:x], voff) {
				return false, placeAt(b.data[at:], voff), nil
			}
			at = x
		}
	}
	if !p.aligned() {
		return true, p, nil
	}
	end, err := q.end(p)
	return l.to(p.tid, p.pos, end, p.voff), p, err
}

// hole is a place in the file where no alignment begins: between two records
// that follow each other.
type hole struct{ prev, next place }

// finder finds places in a file for a region to which an index does not lead.
type finder struct {
	bf *BamFile
	ix *Index

	mu    sync.Mutex
	list  []hole   // found so far, in order
	ends  []uint64 // where the chunks of the sequences before each one end
	marks map[int32]*refMarks
}

func (bf *BamFile) finder() *finder {
	bf.mu.RLock()
	defer bf.mu.RUnlock()
	return bf.find
}

func (f *finder) known(tid int32, pos int64) (hole, bool) {
	f.mu.Lock()
	defer f.mu.Unlock()
	i := sort.Search(len(f.list), func(i int) bool { return !f.list[i].next.before(tid, pos) })
	if i < len(f.list) && (f.list[i].prev.voff == 0 || f.list[i].prev.before(tid, pos)) {
		return f.list[i], true
	}
	return hole{}, false
}

func (f *finder) put(q *prober, prev, next place) (hole, error) {
	h := hole{prev, next}
	for _, p := range [...]place{prev, next} {
		if p.voff == 0 || p.voff == fileEnd.voff {
			continue
		}
		if ok, at, err := q.reached(f.ix, p); err != nil {
			return h, err
		} else if !ok {
			return h, &wrongIndex{bf: f.bf, ix: f.ix, at: f.bf.point(at.tid, at.pos)}
		}
	}
	f.mu.Lock()
	defer f.mu.Unlock()
	i, ok := slices.BinarySearchFunc(f.list, h, func(a, b hole) int { return cmp.Compare(a.next.voff, b.next.voff) })
	if !ok {
		f.list = slices.Insert(f.list, i, h)
	}
	return h, nil
}

// hole returns the first record of the file that begins at x or later on a
// sequence, and the one before it, which proves that. The index only helps to
// find the place.
func (f *finder) hole(q *prober, tid int32, x int64) (hole, error) {
	if h, ok := f.known(tid, x); ok {
		return h, nil
	}
	// try looks at the records around a place: 0 if it is the right one, less
	// if that is behind it, more if it is in front.
	var prev, next place
	try := func(voff uint64) (int, error) {
		var err error
		if next, err = q.at(voff); err != nil {
			return 0, err
		}
		if next.before(tid, x) {
			return -1, nil
		}
		ok := false
		if prev, ok, err = q.before(next.voff); err != nil {
			return 0, err
		}
		if !ok {
			prev = place{}
		} else if !prev.before(tid, x) {
			return 1, nil
		}
		return 0, nil
	}
	if s, err := try(f.guess(tid, x)); err == nil && s == 0 {
		return f.put(q, prev, next)
	}
	marks, i := f.near(tid, x)
	lo, hi := -1, len(marks) // too early, too late
	for step := 1; hi-lo > 1; step *= 2 {
		i = min(max(i, lo+1), hi-1)
		s, err := try(marks[i])
		if err != nil {
			return hole{}, err
		}
		switch {
		case s == 0:
			return f.put(q, prev, next)
		case s < 0:
			if lo = i; hi < len(marks) {
				i = (lo + hi) / 2
			} else {
				i += step
			}
		default:
			if hi = i; lo >= 0 {
				i = (lo + hi) / 2
			} else {
				i -= step
			}
		}
	}
	if lo < 0 {
		return hole{}, &wrongIndex{bf: f.bf, at: f.bf.point(tid, x)}
	}
	// inside a chunk: read on
	rr := newRecordReader(f.bf.f, f.bf.Size)
	rr.file = f.bf
	prev, next = place{}, fileEnd
	err := rr.scan(marks[lo], fileEnd.voff, func(rec []byte, voff uint64) bool {
		p := place{voff: voff, tid: int32(le32(rec)), pos: int64(int32(le32(rec[4:]))), flag: le16(rec[14:])}
		if !p.before(tid, x) {
			next = p
			return false
		}
		prev = p
		return true
	})
	if err != nil {
		return hole{}, err
	}
	return f.put(q, prev, next)
}

// before returns where the chunks of all sequences in front of one end.
func (f *finder) before(tid int32) uint64 {
	f.mu.Lock()
	defer f.mu.Unlock()
	if f.ends == nil {
		f.ends = make([]uint64, len(f.ix.Refs)+1)
		at := f.bf.FirstVoff
		for t := range f.ix.Refs {
			f.ends[t] = at
			for _, c := range f.ix.Refs[t].Chunks {
				at = max(at, c.End)
			}
		}
		f.ends[len(f.ix.Refs)] = at
	}
	return f.ends[tid]
}

// guess returns where the reads of a sequence that begin before x end in the
// file, if no chunk with reads around x is behind them.
func (f *finder) guess(tid int32, x int64) uint64 {
	ix, ri := f.ix, &f.ix.Refs[tid]
	at := f.before(tid)
	for l := uint(0); l <= ix.Depth; l++ {
		first := binFirst(l)
		if i := ri.from(uint32(first+x>>(ix.MinShift+3*(ix.Depth-l)))) - 1; i >= 0 && int64(ri.Bins[i].num) >= first {
			for _, c := range ri.chunks(&ri.Bins[i]) {
				at = max(at, c.End)
			}
		}
	}
	return at
}

// refMarks are the places in the file where chunks of a sequence begin or
// end, with those next to it on both sides.
type refMarks struct {
	voff []uint64
	lo   []int64 // no record behind the mark begins before this
}

// near returns the marks of a sequence, and which of them is likely to be the
// place of position x.
func (f *finder) near(tid int32, x int64) ([]uint64, int) {
	before := f.before(tid)
	f.mu.Lock()
	defer f.mu.Unlock()
	m := f.marks[tid]
	if m == nil {
		ix, ri := f.ix, &f.ix.Refs[tid]
		m = &refMarks{[]uint64{before}, []int64{-1}}
		type at struct {
			voff uint64
			lo   int64
		}
		var all []at
		for i := range ri.Bins {
			b := &ri.Bins[i]
			start, _ := ix.binRange(b.num)
			for _, c := range ri.chunks(b) {
				all = append(all, at{c.Beg, start}, at{c.End, start})
			}
		}
		slices.SortFunc(all, func(a, b at) int { return cmp.Compare(a.voff, b.voff) })
		add := func(v uint64, lo int64) {
			if k := len(m.voff) - 1; m.voff[k] == v {
				m.lo[k] = max(m.lo[k], lo)
			} else if v > m.voff[k] {
				m.voff, m.lo = append(m.voff, v), append(m.lo, lo)
			}
		}
		most := int64(0)
		for _, a := range all {
			most = max(most, a.lo)
			add(a.voff, most)
		}
		end := uint64(f.bf.Size) << 16 // or the next sequence with chunks
		for t := int(tid) + 1; t < len(ix.Refs); t++ {
			if cs := ix.Refs[t].Chunks; len(cs) > 0 {
				end = slices.MinFunc(cs, func(a, b Chunk) int { return cmp.Compare(a.Beg, b.Beg) }).Beg
				break
			}
		}
		add(end, math.MaxInt64)
		if f.marks == nil {
			f.marks = map[int32]*refMarks{}
		}
		f.marks[tid] = m
	}
	return m.voff, sort.Search(len(m.lo), func(i int) bool { return m.lo[i] > x }) - 1
}

// ------------------------------------------------------------------- CRAM

// readCram is readBam for CRAM files.
func (r *recordReader) readCram(p *proof, stop *bool, scan func(beg, end uint64) error) error {
	c := p.bf.cram
	r.lines = nil
	if p.find != nil {
		r.lines = p.find.ix.lines
	}
	defer func() { r.lines = nil }()
	if r.lines != nil {
		if p.lead {
			if err := c.vouch(r.lines, p.tid, p.ts, true, int64(p.bf.SpanP99)); err != nil {
				return err
			}
		}
		if p.after == nil {
			if err := c.vouch(r.lines, p.tid, p.te, false, 0); err != nil {
				return err
			}
		}
	}
	for _, ch := range p.chunks {
		if err := scan(ch.Beg, ch.End); err != nil {
			return err
		}
		if *stop {
			break
		}
	}
	return nil
}

// craiLines are the lines of an index file in the order of the slices.
type craiLines struct {
	es   []craiEntry
	at   []int32         // where those of a slice begin, and the end
	seen []atomic.Uint32 // sets of slices that have been compared with the file
}

func newCraiLines(es []craiEntry) *craiLines {
	l := &craiLines{es: slices.Clone(es)}
	slices.SortStableFunc(l.es, craiOrder)
	for i := range l.es {
		if i == 0 || l.es[i].addr() != l.es[i-1].addr() {
			l.at = append(l.at, int32(i))
		}
	}
	l.seen = make([]atomic.Uint32, len(l.at)/32+1)
	l.at = append(l.at, int32(len(es)))
	return l
}

func (l *craiLines) n() int { return len(l.at) - 1 }

func (l *craiLines) of(k int) []craiEntry { return l.es[l.at[k]:l.at[k+1]] }

func (l *craiLines) known(k int) bool { return l.seen[k>>5].Load()>>(k&31)&1 != 0 }

func (l *craiLines) note(k int) { l.seen[k>>5].Or(1 << (k & 31)) }

// covers tells whether a line of slice k has the range of x; what is behind
// the end of the sequence does not matter.
func (c *cramFile) covers(l *craiLines, k int, x craiEntry) bool {
	end := min(x.start+x.span, c.bf.Refs[x.tid].Len+1)
	return slices.ContainsFunc(l.of(k), func(e craiEntry) bool {
		return e.tid == x.tid && e.start <= x.start && e.start+e.span >= end
	})
}

// vouch compares the lines of the slices next to position pos of a sequence
// with the file: where a region begins (start) those that end before it, else
// the first one behind it.
func (c *cramFile) vouch(l *craiLines, tid int32, pos int64, start bool, span int64) error {
	n := l.n()
	// the first slice that begins at pos or later
	k := sort.Search(n, func(k int) bool {
		e := &l.es[l.at[k]]
		return e.tid < 0 || e.tid > tid || e.tid == tid && e.start-1 >= pos
	})
	if !start {
		return c.agree(l, k)
	}
	const most = 16
	for i := k; i >= 0 && i > k-most; i-- {
		if err := c.agree(l, i); err != nil {
			return err
		}
		// two in front of it at least, and as far as reads may reach
		if i <= k-2 {
			if e := l.es[l.at[i+1]-1]; e.tid != tid || e.start < pos-4*span {
				break
			}
		}
	}
	return nil
}

// agree compares the lines of slice k with what its header says or, if it has
// several sequences, with its records.
func (c *cramFile) agree(l *craiLines, k int) error {
	if k >= l.n() || l.known(k) {
		return nil
	}
	e := l.of(k)[0]
	h, err := c.header(e.cont)
	if err != nil || !slices.Contains(h.marks, e.rel) {
		return &wrongIndex{bf: c.bf, at: c.bf.point(e.tid, e.start-1)}
	}
	if h.tid != -1 {
		sh, err := c.sliceHead(h, e.cramSlice)
		if err != nil {
			return err
		}
		own := []craiEntry{{sh.tid, sh.start, sh.span, e.cramSlice}}
		if sh.tid == -2 || c.ownSpans.Load() {
			if own, err = c.spansOf(e.cramSlice); err != nil {
				return err
			}
		}
		for _, x := range own {
			if x.tid >= 0 && !c.covers(l, k, x) {
				return &wrongIndex{bf: c.bf, at: c.bf.point(x.tid, x.start-1)}
			}
		}
	}
	l.note(k)
	return nil
}

// agrees compares the lines of a slice that has been decoded with its header
// and, if it has several sequences, its records.
func (c *cramFile) agrees(l *craiLines, d *cramSliceData) error {
	k, ok := slices.BinarySearchFunc(l.at[:l.n()], d.addr, func(i int32, a int64) int { return cmp.Compare(l.es[i].addr(), a) })
	if !ok || l.known(k) {
		return nil
	}
	own := []craiEntry{{tid: d.head.tid, start: d.head.start, span: d.head.span}}
	if d.head.tid == -2 || d.head.tid >= 0 && c.ownSpans.Load() {
		own = d.spans(cramSlice{})
	}
	for _, e := range own {
		if e.tid >= 0 && !c.covers(l, k, e) {
			return &wrongIndex{bf: c.bf, at: c.bf.point(e.tid, e.start-1)}
		}
	}
	l.note(k)
	return nil
}
