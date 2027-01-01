package main

// Fast DEFLATE decoder specialised for BGZF blocks.
//
// A BGZF block is small (<= 64 KiB), fully in memory, independent of its
// neighbours, and its uncompressed size is stored in the footer. Two things
// follow, and make this decoder much faster than one that takes a block at a
// time:
//
//   - One thread decodes several blocks at once (useLanes). Every symbol of a
//     stream waits for the one before it (its length says where the next
//     starts), so a single stream leaves most of the processor idle; the
//     streams take turns in one loop (inflate_amd64.s, inflate_arm64.s; the
//     portable version is in inflate_generic.go).
//   - The loop has hardly any branches that depend on the data, which are
//     expensive when mispredicted: a table lookup that finds a match does not
//     advance, so that a fixed number of lookups followed by one copy serves
//     every mix of literals and matches.
//
// The fast loop stops short of the end of the output; what is left, one
// symbol at a time, is decoded by careful, which checks everything. The fast
// loop checks the output limit and invalid codes, not the end of the input
// and distances that reach back before the block: a damaged block can
// therefore read (never write) outside its own data, which is why there must
// be inSlack readable bytes after the input and window before the output.
// Its result is rejected by the size and CRC-32 of the block.

import (
	"encoding/binary"
	"errors"
	"math/bits"
	"slices"
	"sync"
	"sync/atomic"
	"time"
	"unsafe"
)

var (
	errCorrupt = errors.New("inflate: corrupt deflate stream")
	errCRC     = errors.New("BGZF 块 CRC32 校验失败，文件可能已损坏")
)

// Decode table entries (uint32, bytes b0..b3), literal/length table of
// 2^litBits entries:
//
//	L  literals:  b0 = code bits, b1 = number of literals (1, 2), b2 b3
//	M  match:     b0 = 0x80, b1 = 0, b2 = length (3..64), b3 = code bits +
//	              length extra bits
//	X  special:   b0 = 0xC0, b1 = 0, b2 b3 = v:
//	     v >= 0x8000  sub-table: index bits - 1 = v>>12 & 7, offset = v & 0xfff
//	     v >= 0x4000  length > 64, or with extra bits outside the index:
//	                  code bits = v & 15, length symbol - 257 = v>>4 & 31
//	     v >= 0x2000  end of block, code bits = v & 15
//	     else         invalid code
//
// The low six bits of b0 are what a lookup consumes at once. They are 0 for
// M and X: the window does not move, so further lookups return the same
// entry, and three lookups in a row need no branch in between.
//
// Distance table of 2^distBits entries: b0 = code + extra bits, b1 = code
// bits, b2 b3 = minus the base distance (int16); sub-table pointers have a
// positive b2 b3 (offset > 256), b1 = index bits, b0 = 0; invalid: 0x7fff.
// Entry distNull stands for "no match": no bits, a harmless distance.
const (
	litBits  = 11
	distBits = 8
	litMask  = 1<<litBits - 1
	distMask = 1<<distBits - 1

	litSize  = 1<<litBits + 512  // zlib "enough 288 11 15" = 2342
	distSize = 1<<distBits + 256 // zlib "enough 32 8 15" = 402

	eM   = 0x80
	eX   = 0xC0
	xSub = 0x8000
	xLen = 0x4000
	xEOB = 0x2000

	maxFastLen = 64 // longest match copied by the fast path
	distNull   = 1 << distBits
	dBad       = 0x7fff << 16

	// outMargin: the last bytes of a block are left to careful. A step of the
	// fast loop writes at most 6 literals and 64 bytes.
	outMargin = 72
	// window is the farthest distance of a match.
	window = 32 << 10
	// inSlack: a byte of output takes at most 15 bits of input, so a damaged
	// block runs at most 120 KiB past its input before its output is full.
	inSlack = 128 << 10

	// Blocks where fewer symbols than this are matches (in 1/2^15) are
	// decoded by the loop for literals.
	litMode = 5 * 32768 / 100
)

var (
	lenBase   = [29]uint16{3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258}
	lenExtra  = [29]uint8{0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0}
	distBase  = [30]uint16{1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577}
	distExtra = [30]uint8{0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13}
	preOrder  = [19]uint8{16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15}
	distTmpl  [32]uint32 // distance entries without the code bits
	preTmpl   [19]uint32 // code length code entries without the code bits

	fixedLit  [litSize]uint32 // tables of the fixed Huffman codes
	fixedDist [distSize]uint32
)

// infJob is one block to decompress.
type infJob struct {
	in  []byte // DEFLATE data; inSlack more bytes must be readable
	out []byte // exactly the uncompressed size; window bytes before it must be readable
	crc uint32 // expected CRC-32, if check is set
	// check: verify the CRC-32
	check bool
	err   error // result
}

// lane is the state of one block being decoded.
type lane struct {
	lit  [litSize]uint32
	dist [distSize]uint32
	p    uint64 // position of the next input bit: 8*ina + bit number
	o    uint64 // position of the next output byte: outa + index
	lim  uint64 // the fast loop runs while o <= lim
	oend uint64 // end of the output
	pend uint64 // end of the input
	ina  uint64 // address of the input for the assembly loop, else 0
	outa uint64 // address of the output for the assembly loop, else 0
	in   unsafe.Pointer
	out  unsafe.Pointer
	job  *infJob
	// litMode: few matches are expected in this DEFLATE block
	litMode bool
	final   bool // last DEFLATE block of the stream
}

// laneSet is the working memory of a decoder: the lanes, and scratch space
// for the table builder.
type laneSet struct {
	l    [maxLanes]lane
	symb [16][512]uint16 // symbols by code length, ascending: literals, end of block and lengths, distances
	cLit [16]uint32      // number of literals of every code length
	cLen [16]uint32      // ... plus end of block and lengths
	cAll [16]uint32      // ... plus distances
	pre  [128]uint32     // code length code
	litR [256]uint32     // reversed codes of the literals, by code length
	litE [256]uint32     // their entries (literal in b2)
}

// inflater decompresses BGZF blocks. The zero value is ready to use; it is
// not safe for concurrent use.
type inflater struct {
	z       *laneSet
	scratch []byte // for blocks without readable surroundings
	one     [1]infJob
}

// loopKind is a way to decode: so many blocks at a time, with the first
// version of the loops or the second (x86, see tools/gen_inflate_amd64.py).
type loopKind struct {
	lanes int
	wide  bool
}

// loopTuner finds out what is quickest on this processor: that depends on how
// much it does at once, on the size of its first-level cache, and on the time
// it takes for some instructions. The first full batches of a run are decoded
// in all ways in turn, the rest in the best one.
type loopTuner struct {
	kinds []loopKind   // the first one is used until the others are known
	given atomic.Int32 // batches given out for a trial
	pick  atomic.Int32
	mu    sync.Mutex
	rates [][]float64
	have  int
}

const loopTrials = 24 // of each kind

var loops = loopTuner{kinds: loopKinds()}

func (t *loopTuner) best() loopKind { return t.kinds[t.pick.Load()] }

// choose returns the way to decode the next batch, and its number if the time
// is to be reported, else -1.
func (t *loopTuner) choose(jobs []infJob) (loopKind, int) {
	n := int32(len(t.kinds))
	if n > 1 && len(jobs) == useBatch && t.given.Load() < n*loopTrials {
		size := 0
		for i := range jobs {
			size += len(jobs[i].out)
		}
		if size > useBatch*bgzfMaxBlock/2 {
			if k := t.given.Add(1) - 1; k < n*loopTrials {
				return t.kinds[k%n], int(k % n)
			}
		}
	}
	return t.best(), -1
}

func (t *loopTuner) report(k int, jobs []infJob, d time.Duration) {
	size := 0
	for i := range jobs {
		size += len(jobs[i].out)
	}
	t.mu.Lock()
	defer t.mu.Unlock()
	if t.rates == nil {
		t.rates = make([][]float64, len(t.kinds))
	}
	t.rates[k] = append(t.rates[k], float64(size)/float64(d+1))
	if t.have++; t.have < len(t.kinds)*loopTrials {
		return
	}
	best, top := 0, 0.0
	for i, r := range t.rates {
		slices.Sort(r)
		m := r[len(r)/2]
		if i == 0 {
			m *= 1.03 // another way has to be clearly better
		}
		if m > top {
			best, top = i, m
		}
	}
	t.pick.Store(int32(best))
}

// decode decompresses independent blocks; the result of each is in its err.
func (f *inflater) decode(jobs []infJob) {
	kind, trial := loops.choose(jobs)
	if trial < 0 {
		f.decodeWith(jobs, kind)
		return
	}
	t := time.Now()
	f.decodeWith(jobs, kind)
	loops.report(trial, jobs, time.Since(t))
}

func (f *inflater) decodeWith(jobs []infJob, kind loopKind) {
	if f.z == nil {
		f.z = new(laneSet)
	}
	z := f.z
	next, live := 0, 0
	for {
		for live < kind.lanes && next < len(jobs) {
			L := &z.l[live]
			L.start(&jobs[next])
			next++
			if z.advance(L, true) {
				live++
			}
		}
		if live == 0 {
			return
		}
		k := z.run(live, kind.wide)
		var on bool
		if k >= maxLanes {
			k -= maxLanes
			z.l[k].job.err = errCorrupt
		} else {
			on = z.advance(&z.l[k], false)
		}
		if !on {
			live--
			if k != live { // the last lane takes the free place
				z.l[k] = z.l[live]
			}
		}
	}
}

// inflate decompresses one block given as plain slices; len(out) must be the
// uncompressed size.
func (f *inflater) inflate(in, out []byte) error {
	if f.scratch == nil {
		f.scratch = make([]byte, window+2*bgzfMaxBlock+inSlack)
	}
	s := f.scratch
	if len(out) > bgzfMaxBlock || len(in) > bgzfMaxBlock { // not a BGZF block
		s = make([]byte, window+len(out)+len(in)+inSlack)
	}
	o := s[window : window+len(out)]
	i := s[window+len(out) : window+len(out)+len(in)]
	copy(i, in)
	j := &f.one[0]
	*j = infJob{in: i, out: o}
	f.decode(f.one[:])
	copy(out, o)
	err := j.err
	*j = infJob{}
	return err
}

func (L *lane) start(j *infJob) {
	j.err = nil
	L.job = j
	L.in = unsafe.Pointer(unsafe.SliceData(j.in))
	L.out = unsafe.Pointer(unsafe.SliceData(j.out))
	L.ina, L.outa = 0, 0
	if useAsm {
		L.ina, L.outa = uint64(uintptr(L.in)), uint64(uintptr(L.out))
	}
	L.p = L.ina << 3
	L.pend = L.p + uint64(len(j.in))<<3
	L.o = L.outa
	L.oend = L.o + uint64(len(j.out))
	L.lim = 0
	if len(j.out) >= outMargin {
		L.lim = L.oend - outMargin
	}
	L.litMode, L.final = false, false
}

// fast reports whether the fast loop can go on with the lane.
func (L *lane) fast() bool { return L.o <= L.lim && L.oend-L.outa >= outMargin }

// advance does what the fast loop does not: block headers, the last bytes of
// the output, and the end of the stream. It returns false when the block is
// finished (or found corrupt); its result is then in the job.
func (z *laneSet) advance(L *lane, header bool) bool {
	for {
		if header {
			stored, ok := z.header(L)
			if !ok {
				L.job.err = errCorrupt
				return false
			}
			if stored {
				if L.final {
					break
				}
				continue
			}
			header = false
			if L.fast() {
				return true
			}
		}
		eob, ok := L.careful(L.fast())
		if !ok {
			L.job.err = errCorrupt
			return false
		}
		if !eob {
			return true
		}
		if L.final {
			break
		}
		header = true
	}
	j := L.job
	if L.o != L.oend || L.p > L.pend {
		j.err = errCorrupt
	} else if j.check && checksum(j.out) != j.crc {
		j.err = errCRC
	}
	return false
}

// peek returns 57 or more input bits from position p on.
func (L *lane) peek(p uint64) uint64 {
	return ldu64(unsafe.Add(L.in, int(p>>3-L.ina))) >> (p & 7)
}

func ldu64(p unsafe.Pointer) uint64 {
	return binary.LittleEndian.Uint64((*[8]byte)(p)[:])
}

// rev reverses the l low bits of c.
func rev(c uint32, l uint) uint32 { return uint32(bits.Reverse16(uint16(c << ((16 - l) & 15)))) }

// firstCodes computes the first canonical code of every length for codes
// with hi[l] - lo[l] symbols of length l. ok is false for over-subscribed
// codes and for incomplete ones, except a single code of one bit or none.
func firstCodes(code, lo, hi *[16]uint32) (maxLen uint, complete, ok bool) {
	c, left := uint32(0), 1
	for l := 1; l < 16; l++ {
		n := hi[l] - lo[l]
		code[l] = c
		c = (c + n) << 1
		left = left<<1 - int(n)
		if left < 0 {
			return 0, false, false
		}
		if n != 0 {
			maxLen = uint(l)
		}
	}
	return maxLen, left == 0, left == 0 || maxLen <= 1
}

// litEntry is the entry of a symbol with l code bits at this table level.
func litEntry(s uint32, l uint) uint32 {
	switch {
	case s < 256:
		return uint32(l) | 1<<8 | s<<16
	case s == 256:
		return eX | (xEOB|uint32(l))<<16
	case s > 285:
		return eX
	}
	if b := uint32(lenBase[s-257]); lenExtra[s-257] == 0 && b <= maxFastLen {
		return eM | b<<16 | uint32(l)<<24
	}
	return eX | (xLen|(s-257)<<4|uint32(l))<<16
}

// buildLit builds the literal/length table from symb, cLit and cLen. The
// table for n index bits is the one for n-1 bits twice, plus the entries
// that need exactly n bits: codes of n bits, pairs of literals with n bits
// together, and length codes that have n bits with their extra bits.
func (z *laneSet) buildLit(T *[litSize]uint32) (literals, ok bool) {
	var code, zero [16]uint32
	maxLen, complete, ok := firstCodes(&code, &zero, &z.cLen)
	if !ok || maxLen == 0 {
		return false, false
	}
	if !complete {
		for i := range T[:1<<litBits] {
			T[i] = eX
		}
	}
	// end of block and lengths, listed by the number of index bits they need
	var head [litBits + 1]uint8
	var next, mlen [64]uint8
	var msym, mrev [64]uint32
	m, eob, pm := uint32(0), false, uint32(0)
	for l := uint(1); l <= maxLen; l++ {
		cc := code[l&15] + z.cLit[l&15]
		for k := z.cLit[l&15]; k < z.cLen[l&15]; k++ {
			s := uint32(z.symb[l&15][k&511])
			if s == 256 {
				eob = true
			} else {
				pm += 1 << (15 - l)
			}
			if l <= litBits {
				m++
				lev := l
				if s > 264 && s < 277 { // extra bits, base length < 64
					if x := uint(lenExtra[s-257]); l+x <= litBits {
						lev = l + x
					}
				}
				i := m & 63
				msym[i], mrev[i], mlen[i] = s, rev(cc, l), uint8(l)
				next[i] = head[lev]
				head[lev] = uint8(i)
			}
			cc++
		}
	}
	if !eob {
		return false, false
	}
	var ofs [litBits + 2]uint32
	nl := uint32(0)
	for n := uint(1); n <= litBits; n++ {
		h := 1 << (n - 1)
		copy(T[h:2*h], T[:h])
		// one literal
		ofs[n] = nl
		cc := code[n&15]
		for _, s := range z.symb[n&15][:z.cLit[n&15]&511] {
			r := rev(cc, n)
			cc++
			e := uint32(s) << 16
			T[r&litMask] = e | 1<<8 | uint32(n)
			z.litR[nl&255] = r
			z.litE[nl&255] = e
			nl++
		}
		// two literals
		for l1 := uint(1); l1 < n; l1++ {
			a0, a1 := ofs[l1], ofs[l1+1]
			if a0 == a1 {
				continue
			}
			A := z.litR[a0&255 : a1]
			E := z.litE[a0&255 : a1]
			E = E[:len(A)]
			for b := ofs[n-l1]; b < ofs[n-l1+1]; b++ {
				c2 := z.litR[b&255] << (l1 & 31)
				e2 := z.litE[b&255]<<8 | 2<<8 | uint32(n)
				for k, r1 := range A {
					T[(r1+c2)&litMask] = E[k] + e2
				}
			}
		}
		// lengths
		for i := head[n]; i != 0; i = next[i&63] {
			s, r, l := msym[i&63], mrev[i&63], uint(mlen[i&63])
			if l == n {
				T[r&litMask] = litEntry(s, l)
				continue
			}
			b := uint32(lenBase[s-257])
			for v := uint32(0); v < 1<<(n-l); v++ {
				e := uint32(eM) | (b+v)<<16 | uint32(n)<<24
				if b+v > maxFastLen {
					e = litEntry(s, l)
				}
				T[(r|v<<l)&litMask] = e
			}
		}
	}
	if maxLen > litBits {
		sb := newSubTables(1<<litBits, litBits)
		for l := uint(litBits + 1); l <= maxLen; l++ {
			cc := code[l&15]
			cnt := z.cLen[l&15]
			for k := uint32(0); k < cnt; k++ {
				r := rev(cc, l)
				cc++
				if r&litMask != sb.cur {
					if !sb.open(r, l, cnt-k, &zero, &z.cLen, maxLen, litSize) {
						return false, false
					}
					T[r&litMask] = eX | (xSub|uint32(sb.bits-1)<<12|sb.start)<<16
				}
				e := litEntry(uint32(z.symb[l&15][k&511]), l-litBits)
				for i := r >> litBits; i < 1<<sb.bits; i += 1 << (l - litBits) {
					T[sb.start+i] = e
				}
			}
		}
	}
	return pm < litMode, true
}

// subTables lays out the second-level tables behind a main table.
type subTables struct {
	next, cur, start uint32
	main, bits       uint
}

func newSubTables(size uint32, mainBits uint) subTables {
	return subTables{next: size + 1, cur: 1 << 31, main: mainBits}
}

// open begins the sub-table of the reversed code r of l bits; rem = number
// of codes of this length still to come, this one included.
func (b *subTables) open(r uint32, l uint, rem uint32, lo, hi *[16]uint32, maxLen uint, size uint32) bool {
	b.cur = r & (1<<b.main - 1)
	n := l - b.main
	left := int(1) << n
	for m := l; m < maxLen; {
		left -= int(rem)
		if left <= 0 {
			break
		}
		n++
		m++
		left <<= 1
		rem = hi[m&15] - lo[m&15]
	}
	b.bits = n
	b.start = b.next
	b.next += 1 << n
	return b.next <= size
}

func distEntry(s uint32, l uint) uint32 {
	e := distTmpl[s&31]
	if e != dBad {
		e += uint32(l) | uint32(l)<<8
	}
	return e
}

// buildDist builds the distance table; base = index of distance symbol 0.
func (z *laneSet) buildDist(T *[distSize]uint32, base uint32) bool {
	T[distNull] = 0xff80 << 16 // distance 128, no bits
	var code [16]uint32
	maxLen, complete, ok := firstCodes(&code, &z.cLen, &z.cAll)
	if !ok {
		return false
	}
	if !complete {
		for i := range T[:1<<distBits] {
			T[i] = dBad
		}
	}
	for n := uint(1); n <= distBits; n++ {
		h := 1 << (n - 1)
		copy(T[h:2*h], T[:h])
		cc := code[n&15]
		for k := z.cLen[n&15]; k < z.cAll[n&15]; k++ {
			T[rev(cc, n)&distMask] = distEntry(uint32(z.symb[n&15][k&511])-base, n)
			cc++
		}
	}
	if maxLen > distBits {
		sb := newSubTables(1<<distBits, distBits)
		for l := uint(distBits + 1); l <= maxLen; l++ {
			cc := code[l&15]
			end := z.cAll[l&15]
			for k := z.cLen[l&15]; k < end; k++ {
				r := rev(cc, l)
				cc++
				if r&distMask != sb.cur {
					if !sb.open(r, l, end-k, &z.cLen, &z.cAll, maxLen, distSize) {
						return false
					}
					T[r&distMask] = sb.start<<16 | uint32(sb.bits)<<8
				}
				e := distEntry(uint32(z.symb[l&15][k&511])-base, l-distBits)
				for i := r >> distBits; i < 1<<sb.bits; i += 1 << (l - distBits) {
					T[sb.start+i] = e
				}
			}
		}
	}
	return true
}

// Code length code entries: [7:0] bits in all, [11:8] code bits, [15:12]
// length, [30:16] repeat count without the extra bits; bit 31: repeat the
// previous length.
func init() {
	for i := range distTmpl {
		distTmpl[i] = dBad
		if i < len(distBase) {
			distTmpl[i] = uint32(uint16(-int16(distBase[i])))<<16 | uint32(distExtra[i])
		}
	}
	for s := range preTmpl {
		switch s {
		case 16:
			preTmpl[s] = 1<<31 | 3<<16 | 2
		case 17:
			preTmpl[s] = 3<<16 | 3
		case 18:
			preTmpl[s] = 11<<16 | 7
		default:
			preTmpl[s] = 1<<16 | uint32(s)<<12
		}
	}
	// the fixed codes
	z := new(laneSet)
	add := func(s, l int) {
		z.symb[l][z.cAll[l]] = uint16(s)
		z.cAll[l]++
	}
	for s := 0; s < 288; s++ {
		switch {
		case s < 144:
			add(s, 8)
		case s < 256:
			add(s, 9)
		case s < 280:
			if s == 256 {
				z.cLit = z.cAll
			}
			add(s, 7)
		default:
			add(s, 8)
		}
	}
	z.cLen = z.cAll
	for s := 0; s < 32; s++ {
		add(288+s, 5)
	}
	if _, ok := z.buildLit(&fixedLit); !ok || !z.buildDist(&fixedDist, 288) {
		panic("inflate: fixed codes")
	}
}

// buildPre builds the table of the code length code.
func (z *laneSet) buildPre(w uint64, n int) bool {
	var lens [19]uint8
	var count, code [8]uint32
	for _, s := range preOrder[:n] {
		l := uint8(w & 7)
		lens[s] = l
		count[l]++
		w >>= 3
	}
	c, sum := uint32(0), uint32(0)
	for l := 1; l < 8; l++ {
		code[l] = c
		c = (c + count[l]) << 1
		sum += count[l] << (7 - l)
	}
	if sum != 128 {
		return false
	}
	for s, l := range lens {
		if l != 0 {
			e := preTmpl[s] + uint32(l) | uint32(l)<<8
			for i := rev(code[l&7], uint(l)); i < 128; i += 1 << (l & 7) {
				z.pre[i] = e
			}
			code[l&7]++
		}
	}
	return true
}

// header reads the header of the next DEFLATE block and builds its tables.
// Stored blocks are copied at once (stored = true).
func (z *laneSet) header(L *lane) (stored, ok bool) {
	if L.p >= L.pend {
		return false, false
	}
	w := L.peek(L.p)
	L.final = w&1 != 0
	typ := w >> 1 & 3
	L.p += 3
	L.litMode = false
	switch typ {
	case 0:
		in, out := L.job.in, L.job.out
		a := int((L.p-L.ina<<3)+7) >> 3
		o := int(L.o - L.outa)
		if a+4 > len(in) {
			return false, false
		}
		n := int(binary.LittleEndian.Uint16(in[a:]))
		if n != int(^binary.LittleEndian.Uint16(in[a+2:])) || a+4+n > len(in) || o+n > len(out) {
			return false, false
		}
		copy(out[o:], in[a+4:a+4+n])
		L.o += uint64(n)
		L.p = (L.ina + uint64(a+4+n)) << 3
		return true, true
	case 1:
		L.lit, L.dist = fixedLit, fixedDist
		return false, true
	case 3:
		return false, false
	}
	w >>= 3
	hlit, hdist, hclen := uint32(w&31)+257, uint32(w>>5&31)+1, int(w>>10&15)+4
	if hlit > 286 || hdist > 30 {
		return false, false
	}
	p := L.p + 14
	if !z.buildPre(L.peek(p), hclen) {
		return false, false
	}
	p += uint64(3 * hclen)
	// Code lengths: every symbol goes to the list of its length. The lists
	// are split into literals, lengths and distances by their sizes when the
	// symbol number passes 256 and hlit.
	cnt := &z.cAll
	*cnt = [16]uint32{}
	i, last := uint32(0), uint32(16)
	for part, stop := range [3]uint32{256, hlit, hlit + hdist} {
		for i < stop {
			if p > L.pend {
				return false, false
			}
			w = L.peek(p)
			for k := 0; k < 4 && i < stop; k++ { // 4 x 14 bits
				e := z.pre[w&127]
				x := uint32(w) & (1<<(e&31) - 1) >> (e >> 8 & 15) // extra bits
				w >>= e & 63
				p += uint64(e & 63)
				if int32(e) >= 0 {
					last = e >> 12 & 15
					c := cnt[last]
					z.symb[last][c&511] = uint16(i)
					cnt[last] = c + 1
					i += e>>16 + x
					continue
				}
				if last == 16 {
					return false, false
				}
				c := cnt[last]
				for end := i + 3 + x; i < end; i++ {
					z.symb[last][c&511] = uint16(i)
					c++
				}
				cnt[last] = c
			}
		}
		if part == 2 {
			break
		}
		split := &z.cLit
		if part == 1 {
			split = &z.cLen
		}
		*split = *cnt
		if last > 0 && last < 16 { // a repeated length can run past the boundary
			for c := cnt[last]; c > 0 && uint32(z.symb[last][(c-1)&511]) >= stop; c-- {
				split[last]--
			}
		}
	}
	L.p = p
	if i != hlit+hdist || p > L.pend {
		return false, false
	}
	if L.litMode, ok = z.buildLit(&L.lit); !ok || !z.buildDist(&L.dist, hlit) {
		return false, false
	}
	return false, true
}

// careful decodes with every check, one symbol at a time: one symbol only,
// or until the end of the DEFLATE block.
func (L *lane) careful(one bool) (eob, ok bool) {
	p, o := L.p, L.o-L.outa
	out := L.job.out
	for {
		if p > L.pend {
			return false, false
		}
		w := L.peek(p)
		e := L.lit[w&litMask]
		if v := e >> 16; e&0xff == eX && v >= xSub {
			w >>= litBits
			p += litBits
			e = L.lit[v&0xfff+uint32(w)&(2<<(v>>12&7)-1)]
		}
		if e&eM == 0 {
			c := uint64(e >> 8 & 0xff)
			if o+c > uint64(len(out)) {
				return false, false
			}
			out[o] = byte(e >> 16)
			if c > 1 {
				out[o+1] = byte(e >> 24)
			}
			o += c
			p += uint64(e & 63)
			if one {
				break
			}
			continue
		}
		var length uint64
		var n uint
		if e&0xff == eX {
			v := e >> 16
			n = uint(v & 15)
			switch {
			case v < xEOB:
				return false, false
			case v < xLen:
				L.p, L.o = p+uint64(n), o+L.outa
				return true, L.p <= L.pend
			}
			i := v >> 4 & 31
			x := uint(lenExtra[i])
			length = uint64(lenBase[i]) + w>>n&(1<<x-1)
			n += x
		} else {
			length = uint64(e >> 16 & 0xff)
			n = uint(e >> 24)
		}
		p += uint64(n)
		w = L.peek(p)
		d := L.dist[w&distMask]
		if x := int32(d) >> 16; x > distNull && x != 0x7fff {
			w >>= distBits
			p += distBits
			d = L.dist[d>>16+uint32(w)&(1<<(d>>8&15)-1)]
		}
		if int32(d) >= 0 {
			return false, false
		}
		dn, dc := uint(d&0xff), uint(d>>8&0xff)
		dist := uint64(-(int32(d) >> 16)) + w&(1<<dn-1)>>dc
		p += uint64(dn)
		if o < dist || o+length > uint64(len(out)) {
			return false, false
		}
		if dist >= length {
			copy(out[o:o+length], out[o-dist:])
			o += length
		} else {
			for end := o + length; o < end; o++ {
				out[o] = out[o-dist]
			}
		}
		if one {
			break
		}
	}
	L.p, L.o = p, o+L.outa
	return false, p <= L.pend
}
