package main

import (
	"encoding/binary"
	"math"
	"testing"
)

// mkRec builds a BAM record (without the block_size prefix).
func mkRec(mapq uint8, flag uint16, cig []uint32, lseq int, aux []byte) []byte {
	name := []byte("read1\x00")
	b := make([]byte, 32)
	binary.LittleEndian.PutUint32(b[0:], 0)
	binary.LittleEndian.PutUint32(b[4:], 100)
	b[8] = byte(len(name))
	b[9] = mapq
	binary.LittleEndian.PutUint16(b[12:], uint16(len(cig)))
	binary.LittleEndian.PutUint16(b[14:], flag)
	binary.LittleEndian.PutUint32(b[16:], uint32(lseq))
	b = append(b, name...)
	for _, c := range cig {
		b = binary.LittleEndian.AppendUint32(b, c)
	}
	b = append(b, make([]byte, (lseq+1)/2+lseq)...)
	return append(b, aux...)
}

func op(l uint32, o byte) uint32 {
	return l<<4 | uint32(map[byte]int{'M': 0, 'I': 1, 'D': 2, 'N': 3, 'S': 4, 'H': 5, '=': 7, 'X': 8}[o])
}

func tagInt(k string, typ byte, v int64) []byte {
	b := []byte{k[0], k[1], typ}
	switch typ {
	case 'c', 'C', 'A':
		return append(b, byte(v))
	case 's', 'S':
		return binary.LittleEndian.AppendUint16(b, uint16(v))
	default:
		return binary.LittleEndian.AppendUint32(b, uint32(v))
	}
}

func tagZ(k, v string) []byte { return append([]byte{k[0], k[1], 'Z'}, append([]byte(v), 0)...) }

func tagF(k string, v float32) []byte {
	return binary.LittleEndian.AppendUint32([]byte{k[0], k[1], 'f'}, math.Float32bits(v))
}

func tagB(k string, sub byte, n int) []byte {
	b := binary.LittleEndian.AppendUint32([]byte{k[0], k[1], 'B', sub}, uint32(n))
	esz := map[byte]int{'c': 1, 'C': 1, 's': 2, 'S': 2, 'i': 4, 'I': 4, 'f': 4}[sub]
	return append(b, make([]byte, n*esz)...)
}

func cat(parts ...[]byte) []byte {
	var b []byte
	for _, p := range parts {
		b = append(b, p...)
	}
	return b
}

func TestReadQualTags(t *testing.T) {
	for _, typ := range []byte{'c', 'C', 's', 'S', 'i', 'I'} {
		aux := cat(tagZ("RG", "g1"), tagB("ML", 'C', 7), tagB("XB", 'f', 3), tagInt("NH", typ, 3), tagInt("NM", typ, 17),
			tagInt("XS", 'A', '+'), tagInt("AS", typ, 90), tagF("de", 0.125))
		q := readQualTags(aux)
		if !q.hasNH || q.nh != 3 || !q.hasNM || q.nm != 17 || q.hasXS || !q.hasAS || q.as != 90 || !q.hasDe || q.de != 0.125 {
			t.Fatalf("type %c: %+v", typ, q)
		}
	}
	q := readQualTags(cat(tagInt("AS", 'c', -12), tagInt("XS", 's', -12), tagInt("XT", 'A', 'R'), tagInt("X0", 'C', 2)))
	if q.as != -12 || q.xs != -12 || q.xt != 'R' || q.x0 != 2 {
		t.Fatalf("signed/char tags: %+v", q)
	}
	// truncated data: keep what was read, never panic
	full := cat(tagInt("NM", 'C', 5), tagZ("MD", "10A5"), tagInt("NH", 'C', 2))
	for i := range full {
		readQualTags(full[:i])
	}
	if q := readQualTags(full[:len(full)-1]); !q.hasNM || q.hasNH {
		t.Fatalf("truncated: %+v", q)
	}
	if q := readQualTags(cat(tagInt("NM", 'C', 1), []byte{'Z', 'Z', 'B', 'q', 1, 0, 0, 0, 9}, tagInt("NH", 'C', 2))); !q.hasNM || q.hasNH {
		t.Fatalf("bad array subtype: %+v", q)
	}
}

func TestUniqueTags(t *testing.T) {
	cases := []struct {
		aux  []byte
		want bool
	}{
		{nil, true},
		{tagInt("NH", 'C', 1), true},
		{tagInt("NH", 'C', 2), false},
		{cat(tagInt("AS", 'C', 150), tagInt("XS", 'C', 0)), true},
		{cat(tagInt("AS", 'C', 150), tagInt("XS", 'C', 150)), false},
		{cat(tagInt("XS", 'c', -3), tagInt("AS", 'c', -5)), false},
		{cat(tagInt("AS", 'c', -3), tagInt("XS", 'c', -5)), true},
		{cat(tagInt("AS", 'c', -3), tagInt("XS", 'A', '-')), true}, // HISAT2 strand
		{tagInt("XS", 'C', 40), true},                              // XS without AS
		{tagInt("X0", 'C', 1), true},
		{tagInt("X0", 'C', 4), false},
		{tagInt("XT", 'A', 'U'), true},
		{tagInt("XT", 'A', 'R'), false},
		{tagZ("XA", "chr2,+100,150M,0;"), true}, // worse alternative hits are fine
	}
	for i, c := range cases {
		q := readQualTags(c.aux)
		if got := uniqueTags(&q); got != c.want {
			t.Errorf("case %d: got %v want %v", i, got, c.want)
		}
	}
}

func TestIdentity(t *testing.T) {
	eq := func(a, b float64) bool { return math.Abs(a-b) < 1e-12 }
	cig := func(ops ...uint32) []byte {
		var b []byte
		for _, o := range ops {
			b = binary.LittleEndian.AppendUint32(b, o)
		}
		return b
	}
	cs := cigarStats(cig(op(5, 'S'), op(50, 'M'), op(2, 'I'), op(48, 'M'), op(10, 'D'), op(300, 'N'), op(2, 'M'), op(7, 'H')))
	if cs.aln != 100 || cs.ins != 2 || cs.del != 10 || cs.gaps != 2 || !cs.hasM {
		t.Fatalf("cigarStats %+v", cs)
	}
	q := readQualTags(tagInt("NM", 'C', 15)) // 15 = 3 mismatches + 2 ins + 10 del
	if id, ok := identity(&cs, &q); !ok || !eq(id, 97.0/102) {
		t.Fatalf("NM identity %v %v", id, ok)
	}
	// =/X CIGAR without NM
	cs = cigarStats(cig(op(40, '='), op(1, 'X'), op(59, '='), op(1, 'D'), op(10, '=')))
	q = qualTags{}
	if id, ok := identity(&cs, &q); !ok || !eq(id, 109.0/111) {
		t.Fatalf("=/X identity %v %v", id, ok)
	}
	// M CIGAR: de:f, else unknown
	cs = cigarStats(cig(op(100, 'M')))
	q = readQualTags(tagF("de", 0.05))
	if id, ok := identity(&cs, &q); !ok || id != 1-float64(float32(0.05)) {
		t.Fatalf("de identity %v %v", id, ok)
	}
	q = qualTags{}
	if _, ok := identity(&cs, &q); ok {
		t.Fatal("identity without NM/de should be unknown")
	}
	// NM smaller than indels (bad data) clamps to zero mismatches
	cs = cigarStats(cig(op(50, 'M'), op(5, 'D'), op(50, 'M')))
	q = readQualTags(tagInt("NM", 'C', 1))
	if id, _ := identity(&cs, &q); !eq(id, 100.0/101) {
		t.Fatalf("clamped identity %v", id)
	}
}

func TestQualPass(t *testing.T) {
	cig := []uint32{op(10, 'S'), op(80, 'M'), op(5, 'I'), op(15, 'M')}
	raw := func() []byte {
		var b []byte
		for _, o := range cig {
			b = binary.LittleEndian.AppendUint32(b, o)
		}
		return b
	}()
	rec := mkRec(60, 0, cig, 110, cat(tagInt("NM", 'C', 9), tagInt("NH", 'C', 1)))
	if auxData(rec) == nil || !readQualTags(auxData(rec)).hasNM {
		t.Fatal("auxData")
	}
	for _, c := range []struct {
		f          Filter
		pass, unkn bool
	}{
		{Filter{MinLen: 100}, true, false},
		{Filter{MinLen: 101}, false, false},    // 80+5+15 = 100 aligned read bases
		{Filter{MinIdent: 0.95}, false, false}, // (95-4)/(95+1) = 0.9479
		{Filter{MinIdent: 0.94}, true, false},
		{Filter{Unique: true}, true, false},
	} {
		ok, unk := qualPass(rec, raw, &c.f)
		if ok != c.pass || unk != c.unkn {
			t.Errorf("%+v: got %v,%v", c.f, ok, unk)
		}
	}
	multi := mkRec(60, 0, cig, 110, tagInt("NH", 'C', 2))
	if ok, _ := qualPass(multi, raw, &Filter{Unique: true}); ok {
		t.Error("NH:2 passed unique")
	}
	if ok, unk := qualPass(multi, raw, &Filter{MinIdent: 0.9}); !ok || !unk {
		t.Error("missing NM should keep the read and report it")
	}
	f := Filter{Excl: 1796, MinMapQ: 0, Unique: true, Primary: true}
	if ex, _, q := f.flagsAndMapQ(); ex != 1796|0x800 || q != 1 {
		t.Errorf("flagsAndMapQ %d %d", ex, q)
	}
	f = Filter{MinIdent: 95, MinLen: -3, MinMapQ: -1}
	f.normalize()
	if f.MinIdent != 0.95 || f.MinLen != 0 || f.MinMapQ != 0 {
		t.Errorf("normalize %+v", f)
	}
	f = Filter{MinIdent: math.NaN()}
	if f.normalize(); f.MinIdent != 0 {
		t.Errorf("NaN normalize %+v", f)
	}
}
