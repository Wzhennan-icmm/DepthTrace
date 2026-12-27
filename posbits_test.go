package main

import (
	"math/rand"
	"reflect"
	"testing"
)

func TestPosBits(t *testing.T) {
	eachLoop(t, testPosBits)
}

func testPosBits(t *testing.T) {
	r := rand.New(rand.NewSource(5))
	random := func(n, one int) ([]uint64, []bool) {
		w, b := make([]uint64, (n+63)/64), make([]bool, n)
		for i := range b {
			if r.Intn(one) == 0 {
				b[i] = true
				w[i/64] |= 1 << (i % 64)
			}
		}
		return w, b
	}
	same := func(what string, w []uint64, b []bool) {
		t.Helper()
		for i := range w {
			for k := 0; k < 64; k++ {
				if w[i]>>k&1 != 0 != (i*64+k < len(b) && b[i*64+k]) {
					t.Fatalf("%s: position %d of %d is wrong", what, i*64+k, len(b))
				}
			}
		}
	}
	for i := 0; i < 20000; i++ {
		n := 1 + r.Intn(300)
		if r.Intn(20) == 0 {
			n = 1 + r.Intn(3000)
		}
		// qualities, at the end of their memory or not
		mem := make([]byte, n+[]int{0, r.Intn(40), 100}[r.Intn(3)])
		top := []int{42, 94, 256}[r.Intn(3)]
		for k := range mem {
			mem[k] = byte(r.Intn(top))
		}
		q := mem[:n]
		lo := r.Intn(50)
		hi := lo + 1 + r.Intn(60)
		switch r.Intn(6) {
		case 0:
			hi = 256
		case 1:
			lo, hi = r.Intn(260), r.Intn(300)
		}
		w, b := make([]uint64, (n+63)/64), make([]bool, n)
		for k := range w {
			w[k] = r.Uint64()
		}
		for k, v := range q {
			b[k] = int(v) >= lo && int(v) < hi
		}
		qualBits(w, q, lo, hi)
		same("qualBits", w, b)

		w, b = random(n, 1+r.Intn(4))
		s := r.Intn(n + 1)
		l := r.Intn(n + 1 - s)
		c := 0
		for _, x := range b[s : s+l] {
			if x {
				c++
			}
		}
		if got := countBits(w, s, s+l); got != c {
			t.Fatalf("countBits %d-%d: %d, want %d", s, s+l, got, c)
		}
		end := 0
		for k, x := range b {
			if x {
				end = k + 1
			}
		}
		if got := endOfBits(w); got != end {
			t.Fatalf("endOfBits: %d, want %d", got, end)
		}
		for k := s; k < s+l; k++ {
			if x := bitsAt(w, k); x&1 != 0 != b[k] {
				t.Fatalf("bitsAt %d", k)
			}
		}
		cnt := make([]int32, l+cntSlack)
		want := make([]int32, l+cntSlack)
		for k := range cnt {
			cnt[k] = int32(r.Intn(1000) - 500)
			want[k] = cnt[k]
			if k < l && b[s+k] {
				want[k]++
			}
		}
		addBits(cnt, w, s, s+l)
		if !reflect.DeepEqual(cnt, want) {
			t.Fatalf("addBits %d-%d of %d", s, s+l, n)
		}
		var sp []span
		for k := 0; k < n; k++ {
			if b[k] {
				sp = pushSpan(sp, int64(k+77), int64(k+78))
			}
		}
		if got := bitSpans(nil, w, 77); !reflect.DeepEqual(got, sp) {
			t.Fatalf("bitSpans: %v, want %v", got, sp)
		}

		w2, b2 := random(n+r.Intn(200), 1+r.Intn(4))
		d := r.Intn(len(b2) - l + 1)
		orBits(w2, d, w, s, l)
		for k := 0; k < l; k++ {
			b2[d+k] = b2[d+k] || b[s+k]
		}
		same("orBits", w2, b2)
		setBits(w2, d, d+l)
		for k := d; k < d+l; k++ {
			b2[k] = true
		}
		same("setBits", w2, b2)
		clearBits(w, s, s+l)
		for k := s; k < s+l; k++ {
			b[k] = false
		}
		same("clearBits", w, b)

		var pc posCounts
		dif := make([]int32, n)
		ref := make([]int32, n)
		for k := range dif {
			dif[k] = int32(r.Intn(100))
			ref[k] = dif[k]
		}
		pc.foldInto(dif, n, 1)
		sign := int32(1 - 2*r.Intn(2))
		p := pc.get(n)
		last := int32(0)
		for k := 0; k < n; k++ {
			p[k] = int32(r.Intn(100))
			ref[k] += sign * (p[k] - last)
			last = p[k]
		}
		pc.foldInto(dif, n, sign)
		if !reflect.DeepEqual(dif, ref) {
			t.Fatal("foldInto")
		}
	}
}

// Alignments as sets against their lists of blocks.
func TestAlignBits(t *testing.T) {
	r := rand.New(rand.NewSource(6))
	for i := 0; i < 20000; i++ {
		var ops []uint32
		lseq := 0
		for k := 1 + r.Intn(12); k > 0; k-- {
			l := uint32(1 + r.Intn(120)) // (an empty block is a block only for the lists)
			o := "MIDSM=XMD"[r.Intn(9)]
			ops = append(ops, op(l, o))
			if o != 'D' {
				lseq += int(l)
			}
		}
		if r.Intn(10) == 0 {
			lseq = r.Intn(lseq + 1) // shorter than the CIGAR says
		}
		rec := mkRec(60, 0, ops, lseq, nil)
		cig, ok := recordCigar(rec)
		if !ok {
			t.Fatal("CIGAR")
		}
		off := len(rec) - lseq
		for k := off; k < len(rec); k++ {
			rec[k] = byte(r.Intn(42))
		}
		q := recQual(rec)
		minQ, del := r.Intn(45), r.Intn(2) == 0
		if q == nil {
			minQ = 0
		}
		want, x := appendBlocks(nil, 1000, cig, del, q, minQ)
		var set []uint64
		if minQ > 0 {
			set = make([]uint64, (len(q)+63)/64)
			qualBits(set, q, minQ, 256)
		}
		got := bitSpans(nil, alignBits(nil, cig, int(x-1000), set, len(q), del), 1000)
		if len(got) != len(want) || len(got) > 0 && !reflect.DeepEqual(got, want) {
			t.Fatalf("%v from quality %d, D %v:\n%v\nwant %v", ops, minQ, del, got, want)
		}
	}
}

// Damaged or very long alignments do not ask for sets of any size.
func TestSetCigar(t *testing.T) {
	bytes := func(ops ...uint32) (b []byte) {
		for _, x := range ops {
			b = append(b, le32b(x)...)
		}
		return
	}
	for _, x := range []struct {
		cig []byte
		ok  bool
	}{
		{bytes(op(5, 'S'), op(100, 'M'), op(2, 'I'), op(3, 'D'), op(40, '=')), true},
		{bytes(op(100, 'M'), op(5000, 'N'), op(40, 'M')), false},
		{bytes(op(100, 'M'), op(0, 'D'), op(40, 'M')), false},
		{bytes(op(1<<28-1, 'M'), op(1<<28-1, 'D')), false},
		{bytes(op(maxSet, 'M')), true},
		{nil, true},
	} {
		if c, ok := setCigar(x.cig); ok != x.ok || ok && c.ref != int(cigarRefLen(x.cig)) {
			t.Errorf("%v: %+v %v", x.cig, c, ok)
		}
	}
}
