package main

// Per-base tracks of compare: bedGraph text, one line "name \t start \t end
// \t value \n" for every run of equal values. The workers write the lines of
// their task and compress them in the same pass; the consumer joins the runs
// at the borders of tasks.

import (
	"encoding/binary"
	"math/bits"
	"slices"
	"strconv"
	"sync"
	"sync/atomic"
)

// trackRun is a run of positions of equal value in a per-base track.
type trackRun struct {
	start, end int64
	val        int32
}

// trackPart holds the runs of a track in one task. The first and the last may
// go on in the tasks before and after; those between are lines of text, either
// plain or in BGZF blocks.
type trackPart struct {
	n           int // number of runs, but no more than 2
	first, last trackRun
	text        []byte // from textPool
	zip         []byte // inSlack bytes longer than it seems
}

// textPool recycles the texts of trackParts.
var textPool sync.Pool

func freeText(b []byte) {
	if cap(b) > 0 {
		b = b[:0]
		textPool.Put(&b)
	}
}

// trackText writes the trackPart of a track and a task.
type trackText struct {
	trackPart
	head  []byte // name and tab
	endAt int    // the end of the last line: where its digits are in text,
	endN  int    // their number,
	end   int64  // and its value
	z     *runZip
	block []byte // with zips: the text of one block
	zips  bool   // compress
}

// begin starts a new part.
func (t *trackText) begin(name string, zips bool) {
	t.head = append(append(t.head[:0], name...), '\t')
	t.trackPart = trackPart{}
	t.end, t.endN = -1, 0
	t.zips = zips && len(name) <= 200
	if t.zips {
		if t.z == nil {
			t.z = new(runZip)
			t.block = make([]byte, 0, bgzfMaxData+512)
		}
		t.z.begin(len(t.head))
		t.text = t.block
	} else if b, _ := textPool.Get().(*[]byte); b != nil {
		t.text = *b
	}
}

// add appends a run; it begins where the last one ended, or later.
func (t *trackText) add(r trackRun) {
	cur := &t.last
	if t.n == 1 {
		cur = &t.first
	}
	switch {
	case t.n > 0 && cur.end == r.start && cur.val == r.val:
		cur.end = r.end
	case t.n == 0:
		t.first, t.n = r, 1
	case t.n == 1:
		t.last, t.n = r, 2
	default:
		t.line(t.last)
		t.last = r
	}
}

// done returns the part.
func (t *trackText) done() trackPart {
	switch {
	case !t.zips:
		if len(t.text) == 0 {
			freeText(t.text)
			t.text = nil
		}
	case t.z.out == nil && len(t.text) < 32<<10: // let it share a block with others
		t.text = append([]byte(nil), t.text...)
	default:
		t.z.flush(t.text)
		t.zip = t.z.done()
		t.text = nil
	}
	p := t.trackPart
	t.trackPart = trackPart{}
	return p
}

// line writes the line of a run.
func (t *trackText) line(r trackRun) {
	n := len(t.text)
	if need := len(t.head) + 80; cap(t.text)-n < need {
		t.text = slices.Grow(t.text, max(need, n))
	}
	b := t.text[:cap(t.text)]
	s := n + copy(b[n:], t.head)
	e := s
	if r.start == t.end { // as almost always
		*(*[16]byte)(b[s:]) = *(*[16]byte)(b[t.endAt:])
		if t.endN > 16 {
			copy(b[s:], b[t.endAt:t.endAt+t.endN])
		}
		e += t.endN
	} else {
		e += putDec(b[s:], uint64(r.start))
	}
	b[e] = '\t'
	e++
	t.end, t.endAt, t.endN = r.end, e, putDec(b[e:], uint64(r.end))
	v := e + t.endN
	var end int
	if uint32(r.val) < numTail {
		x := &tailTab[uint32(r.val)]
		*(*[8]byte)(b[v:]) = *x
		end = v + int(x[7])
	} else {
		x := strconv.AppendInt(append(b[:v], '\t'), int64(r.val), 10)
		end = len(append(x, '\n'))
	}
	if t.zips {
		if end > bgzfMaxData { // this line begins the next block
			t.z.flush(b[:n])
			copy(b, b[n:end])
			s, e, v, end = s-n, e-n, v-n, end-n
			t.endAt = e
		}
		t.z.line(b, s, e, v, r.val)
	}
	t.text = b[:end]
}

// runZip compresses the lines of a track as BGZF blocks, each a whole number
// of lines. It does not search for matches, it knows where they are:
//
//   - the end of a line, "\t<value>\n", and the beginning of the next one up to
//     the first digit that differs, are the same after an earlier line with
//     that value;
//   - the end of a run begins with the same digits as its start.
type runZip struct {
	deflater
	head  int // length of name and tab
	out   []byte
	size  int          // of the last output
	e     int          // the text before has its sequences
	k     int          // lines in the block
	val   int32        // value of the last line
	seen  [4096]uint16 // by value + 2048: 1 + number of the last line that has it, and a next line
	tail  [8192]uint16 // by line (of 8 bytes or more): the tab before the value,
	start [8192]uint16 // and the start
}

func (z *runZip) begin(head int) {
	z.head = head
	z.out = nil
	z.next()
}

// next begins a block.
func (z *runZip) next() {
	z.reset()
	clear(z.seen[:])
	z.e, z.k = 0, 0
}

// same returns how many digits two different numbers at b[i:] and b[j:] have
// in common at the beginning.
func same(b []byte, i, j int) int {
	x := binary.LittleEndian.Uint64(b[i:]) ^ binary.LittleEndian.Uint64(b[j:])
	if x != 0 {
		return bits.TrailingZeros64(x) >> 3
	}
	x = binary.LittleEndian.Uint64(b[i+8:]) ^ binary.LittleEndian.Uint64(b[j+8:])
	return 8 + bits.TrailingZeros64(x)>>3
}

// line takes the next line of the block: its start is at b[s:], its end at
// b[e:], the tab before its value val at b[v:]. Some bytes after it must be
// readable.
func (z *runZip) line(b []byte, s, e, v int, val int32) {
	if k := z.k; k > 0 {
		// the end of the last line, and the beginning of this one
		t := int(z.tail[(k-1)&8191])
		j := 0
		if x := uint32(z.val) + 2048; x < 4096 {
			j = int(z.seen[x])
			z.seen[x] = uint16(k)
		}
		if j > 0 && t-int(z.tail[(j-1)&8191]) <= window {
			at := s + same(b, s, int(z.start[j&8191]))
			z.add(b, z.e, t, at-t, t-int(z.tail[(j-1)&8191]))
			z.e = at
		} else { // a new value: this line begins like the last one
			from, last := s-z.head, int(z.start[(k-1)&8191])
			if at := s + same(b, s, last); at-from >= 3 {
				z.add(b, z.e, from, at-from, s-last)
				z.e = at
			}
		}
	}
	if c := same(b, e, s); c >= 3 {
		z.add(b, z.e, e, c, e-s)
		z.e = e + c
	}
	z.start[z.k&8191] = uint16(s)
	z.tail[z.k&8191] = uint16(v)
	z.val = val
	z.k++
}

// flush writes the block; b is its text.
func (z *runZip) flush(b []byte) {
	if len(b) == 0 {
		return
	}
	if z.out == nil {
		z.out = make([]byte, 0, z.size+z.size/8+bgzfMaxBlock+inSlack)
	}
	z.finish(b, z.e)
	z.out = z.deflater.block(z.out, b)
	z.next()
}

// done returns the blocks.
func (z *runZip) done() []byte {
	b := slices.Grow(z.out, inSlack)
	z.out, z.size = nil, len(b)
	return b
}

// backWriter digests and writes a track in the background, side by side with
// the other tracks.
type backWriter struct {
	w    *hashWriter
	ch   chan trackPart // text and zip
	buf  []byte         // short pieces are collected
	done chan struct{}
	err  atomic.Value
}

func newBackWriter(w *hashWriter) *backWriter {
	b := &backWriter{w: w, ch: make(chan trackPart, 4), done: make(chan struct{})}
	go func() {
		defer close(b.done)
		for p := range b.ch {
			if b.err.Load() == nil {
				var err error
				if p.zip != nil {
					err = w.writeZipped(p.zip)
				} else {
					_, err = w.Write(p.text)
				}
				if err != nil {
					b.err.Store(err)
				}
			}
			freeText(p.text)
		}
	}()
	return b
}

func (b *backWriter) failed() error {
	err, _ := b.err.Load().(error)
	return err
}

// Write takes a copy of p.
func (b *backWriter) Write(p []byte) (int, error) {
	b.buf = append(b.buf, p...)
	if len(b.buf) >= 64<<10 {
		b.flush()
	}
	return len(p), b.failed()
}

func (b *backWriter) flush() {
	if len(b.buf) > 0 {
		b.ch <- trackPart{text: b.buf}
		b.buf = nil
	}
}

// send writes the text of a part, which the caller gives away.
func (b *backWriter) send(p trackPart) error {
	if p.zip == nil && len(p.text) < 4<<10 {
		_, err := b.Write(p.text)
		freeText(p.text)
		return err
	}
	b.flush()
	b.ch <- p
	return b.failed()
}

func (b *backWriter) close() error {
	b.flush()
	close(b.ch)
	<-b.done
	return b.failed()
}
