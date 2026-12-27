package main

import (
	"context"
	"encoding/binary"
	"fmt"
	"math/rand"
	"os"
	"path/filepath"
	"reflect"
	"sort"
	"testing"
)

// randomBAM writes a sorted BAM with all sorts of alignments and returns it,
// opened and indexed.
func randomBAM(t testing.TB, r *rand.Rand, refs []int64, n int, long bool) *BamFile {
	t.Helper()
	type record struct {
		tid int
		pos int64
		b   []byte
	}
	var recs []record
	le := binary.LittleEndian
	add := func(tid int, pos int64, flag uint16, mq uint8, cig []uint32, lseq int, name string, ntid int, npos int64, aux []byte) {
		if flag&fUnmapped != 0 { // no CIGAR: the index knows its start only
			cig = nil
		}
		b := make([]byte, 32, 64+len(name)+4*len(cig)+2*lseq+len(aux))
		le.PutUint32(b[0:], uint32(tid))
		le.PutUint32(b[4:], uint32(pos))
		b[8] = byte(len(name) + 1)
		b[9] = mq
		le.PutUint16(b[12:], uint16(len(cig)))
		le.PutUint16(b[14:], flag)
		le.PutUint32(b[16:], uint32(lseq))
		le.PutUint32(b[20:], uint32(ntid))
		le.PutUint32(b[24:], uint32(npos))
		b = append(append(b, name...), 0)
		for _, c := range cig {
			b = le.AppendUint32(b, c)
		}
		for i := 0; i < (lseq+1)/2; i++ {
			b = append(b, byte(r.Intn(256)))
		}
		q := byte(r.Intn(42))
		if r.Intn(30) == 0 {
			q = 0xff
		}
		for i := 0; i < lseq; i++ {
			b = append(b, q)
			if q != 0xff && r.Intn(5) == 0 {
				q = byte(r.Intn(42))
			}
		}
		recs = append(recs, record{tid, pos, append(b, aux...)})
	}
	shape := func() (cig []uint32, lseq int, ref int64) {
		nops := 1
		if r.Intn(3) == 0 {
			nops = 1 + r.Intn(8)
		}
		size := 200
		if long {
			nops, size = 1+r.Intn(400), 300
		}
		for i := 0; i < nops; i++ {
			l := uint32(1 + r.Intn(size))
			if r.Intn(60) == 0 {
				l = 0
			}
			k := byte(cMatch)
			if i%2 == 1 || r.Intn(20) == 0 {
				k = []byte{cIns, cDel, cDel, cRefSkip, cSoft, 5, 6, cEqual, cDiff}[r.Intn(9)]
				if k != cEqual && k != cDiff && k != cRefSkip && l > 9 {
					l %= 10
				}
			}
			switch k {
			case cMatch, cEqual, cDiff:
				lseq += int(l)
				ref += int64(l)
			case cIns, cSoft:
				lseq += int(l)
			case cDel, cRefSkip:
				ref += int64(l)
			}
			cig = append(cig, l<<4|uint32(k))
		}
		return
	}
	tags := func(cig []uint32) (a []byte) {
		if r.Intn(4) > 0 {
			a = append(a, tagInt("NM", "cCsSiI"[r.Intn(6)], int64(r.Intn(30)))...)
		} else if r.Intn(2) == 0 {
			a = append(a, tagF("de", float32(r.Intn(40))/100)...)
		}
		if r.Intn(3) == 0 {
			a = append(a, tagInt("NH", 'C', int64(1+r.Intn(3)))...)
		}
		if r.Intn(3) == 0 {
			a = append(append(a, tagInt("AS", 'i', int64(r.Intn(100)))...), tagInt("XS", 'i', int64(r.Intn(100)))...)
		}
		if r.Intn(2) == 0 {
			a = append(a, tagZ("RG", []string{"a", "b"}[r.Intn(2)])...)
		}
		return
	}
	flags := []uint16{0, 16, 256, 512, 1024, 2048, 4, 1024 | 16}
	for i := 0; i < n; i++ {
		tid := r.Intn(len(refs))
		pos := r.Int63n(refs[tid])
		if r.Intn(4) == 0 { // deep places
			pos = min(refs[tid]/2+r.Int63n(500), refs[tid]-1)
		}
		mq := []uint8{0, 0, 10, 29, 30, 60, 60, 60, 60, 255}[r.Intn(10)]
		cig, lseq, ref := shape()
		name := fmt.Sprintf("read%d", i)
		if r.Intn(10) == 0 {
			name = fmt.Sprintf("read%d", r.Intn(50)) // names that come again
		}
		if r.Intn(3) > 0 { // single, sometimes with its CIGAR in the CG tag
			aux := tags(cig)
			if long && r.Intn(5) == 0 {
				v := append([]byte{'C', 'G', 'B', 'I'}, le32b(uint32(len(cig)))...)
				for _, c := range cig {
					v = append(v, le32b(c)...)
				}
				aux = append(aux, v...)
				cig = []uint32{uint32(lseq)<<4 | cSoft, uint32(ref)<<4 | cRefSkip}
			}
			add(tid, pos, flags[r.Intn(len(flags))]*uint16(r.Intn(2)), mq, cig, lseq, name, -1, -1, aux)
			continue
		}
		cig2, lseq2, _ := shape()
		pos2 := min(pos+r.Int63n(300), refs[tid]-1)
		if r.Intn(10) == 0 {
			pos2 = pos
		}
		f1, f2 := uint16(fPaired|fRead1), uint16(fPaired|fRead2)
		if r.Intn(8) == 0 {
			f1 |= flags[r.Intn(len(flags))]
		}
		if r.Intn(8) == 0 {
			f2 |= flags[r.Intn(len(flags))]
		}
		if r.Intn(20) == 0 {
			f1 |= fMateUnmap
		}
		add(tid, pos, f1, mq, cig, lseq, name, tid, pos2, tags(cig))
		add(tid, pos2, f2, uint8(r.Intn(61)), cig2, lseq2, name, tid, pos, tags(cig2))
	}
	sort.SliceStable(recs, func(a, b int) bool {
		if recs[a].tid != recs[b].tid {
			return recs[a].tid < recs[b].tid
		}
		return recs[a].pos < recs[b].pos
	})
	text := "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:a\tSM:s\n@RG\tID:b\tSM:s\n"
	raw := append([]byte("BAM\x01"), le32b(uint32(len(text)))...)
	raw = append(append(raw, text...), le32b(uint32(len(refs)))...)
	for i, l := range refs {
		nm := fmt.Sprintf("ref%d", i)
		raw = append(append(append(append(raw, le32b(uint32(len(nm)+1))...), nm...), 0), le32b(uint32(l))...)
	}
	for _, x := range recs {
		raw = append(append(raw, le32b(uint32(len(x.b)))...), x.b...)
	}
	// blocks of all sizes, some of them empty
	var z []byte
	for len(raw) > 0 {
		k := min(1+r.Intn(bgzfMaxData), len(raw))
		if r.Intn(4) == 0 {
			k = min(1+r.Intn(100), len(raw))
		}
		if r.Intn(20) == 0 {
			z = append(z, bgzfEOF...)
		}
		z = append(z, compressBGZFBlock(raw[:k], []int{1, 1, 6}[r.Intn(3)])...)
		raw = raw[k:]
	}
	z = append(z, bgzfEOF...)
	p := filepath.Join(t.TempDir(), "random.bam")
	if err := os.WriteFile(p, z, 0o644); err != nil {
		t.Fatal(err)
	}
	bf, err := OpenBam(p)
	if err != nil {
		t.Fatal(err)
	}
	ix, err := bf.BuildIndex(context.Background(), 2, nil)
	if err != nil {
		t.Fatal(err)
	}
	bf.setIndex(ix, "", ix.Kind, "")
	return bf
}

func randomFilter(r *rand.Rand) Filter {
	f := DefaultFilter()
	pick := func(n int) bool { return r.Intn(n) == 0 }
	if pick(3) {
		f.Excl = []uint16{0, 4, 1796, 3844, 16}[r.Intn(5)]
	}
	if pick(5) {
		f.Incl = []uint16{1, 16, 64}[r.Intn(3)]
	}
	if pick(2) {
		f.MinMapQ = []int{1, 10, 30, 60, 255}[r.Intn(5)]
	}
	f.CountDel, f.NoOverlap, f.Unique, f.Primary = pick(2), pick(2), pick(4), pick(4)
	if pick(4) {
		f.MinIdent = []float64{0.5, 0.9, 0.95, 1}[r.Intn(4)]
	}
	if pick(4) {
		f.MinLen = 1 + r.Intn(200)
	}
	f.MapQ255Drop, f.NoIdentDrop = pick(3), pick(3)
	return f
}

// Depth from summary tiles must be the same as from the BAM, for every
// filter, and so must be all that is counted beside it.
func TestTiles(t *testing.T) {
	oldTiles, oldCache, oldAll := tiles, blkCache, cacheAll
	defer func() { tiles, blkCache, cacheAll = oldTiles, oldCache, oldAll }()
	r := rand.New(rand.NewSource(11))
	for file := 0; file < 6; file++ {
		refs := []int64{700000, 5000, 131072, 131073, 262144}
		long := file%3 == 2
		n := 12000
		if long {
			n = 500
		}
		bf := randomBAM(t, r, refs, n, long)
		for rep := 0; rep < 120; rep++ {
			flt := randomFilter(r)
			var a, b []*Segment
			for k := 0; k < 1+r.Intn(2); k++ {
				tid := r.Intn(len(refs))
				s, e := int64(0), refs[tid]
				if r.Intn(3) > 0 {
					s = r.Int63n(e)
					e = s + 1 + r.Int63n(e-s)
				}
				bin := []int64{1, 7, 100, 1000, 65536, 20 << 20}[r.Intn(6)]
				a = append(a, NewSegment(tid, s, e, bin, 500, true))
				b = append(b, NewSegment(tid, s, e, bin, 500, true))
			}
			compute := func(segs []*Segment) {
				errs, err := ComputeMulti(context.Background(), []FileSegs{{bf, segs}}, flt, 1+r.Intn(3), nil)
				if err != nil || errs[bf] != nil {
					t.Fatal(err, errs[bf])
				}
			}
			tiles = nil
			compute(a)
			if rep%40 == 0 {
				oldTiles = newTileStore([]int64{64 << 20, 300 << 10}[rep/40%2]) // a store that is too small now and then
			}
			tiles = oldTiles
			before := tiles.hits
			compute(b)
			for k := range a {
				if !reflect.DeepEqual(a[k], b[k]) {
					t.Fatalf("file %d rep %d: region %d:%d-%d bin %d filter %+v: reads %d/%d noIdent %d/%d mapq255 %d/%d max %d/%d",
						file, rep, a[k].Tid, a[k].Start, a[k].End, a[k].Bin, flt, a[k].Reads, b[k].Reads, a[k].NoIdent, b[k].NoIdent, a[k].MapQ255, b[k].MapQ255, a[k].MaxDepth, b[k].MaxDepth)
				}
			}
			if rep%40 == 39 && tiles.max > 1<<20 && tiles.hits == before {
				t.Fatal("the tiles are not used")
			}
		}
		bf.Close()
	}
}
