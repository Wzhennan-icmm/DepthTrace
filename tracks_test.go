package main

import (
	"bytes"
	"crypto/sha256"
	"fmt"
	"math/rand"
	"testing"
)

// The text of a track part is that of its runs, and its BGZF blocks hold the
// same text.
func TestTrackText(t *testing.T) {
	r := rand.New(rand.NewSource(3))
	var tt trackText
	zipped, small := 0, 0
	for i := 0; i < 400; i++ {
		name := []string{"1", "chr1", "chrUn_KI270742v1", "NC_000001.11 with a longer name than usual"}[r.Intn(4)]
		if r.Intn(40) == 0 {
			name = string(bytes.Repeat([]byte{'x'}, 190+r.Intn(20)))
		}
		pos := []int64{0, 5, 90, 99_990, 9_999_000, 12_345_678, 99_999_000, 248_000_000, 999_999_000, 4_000_000_000}[r.Intn(10)]
		n := r.Intn(12)
		if r.Intn(2) == 0 {
			n = r.Intn(30000)
		}
		wide, gaps, deep := r.Intn(3) == 0, r.Intn(3) == 0, r.Intn(5) == 0
		val, first := int32(r.Intn(40)), pos
		var rs []trackRun
		for k := 0; k < n; k++ {
			l := int64(1 + r.Intn(3))
			if wide {
				l = int64(1 + r.Intn(1000))
			}
			if gaps && r.Intn(50) == 0 {
				pos += int64(r.Intn(100000))
			}
			switch {
			case deep:
				val = int32(r.Uint32()) // any value, also negative ones
			case r.Intn(100) == 0:
				val += int32(r.Intn(12000)) - 6000
			default:
				val += int32(r.Intn(5)) - 2
			}
			rs = append(rs, trackRun{pos, pos + l, val})
			pos += l
		}
		// what a plain writer makes of them
		var runs []trackRun
		for _, x := range rs {
			if k := len(runs) - 1; k >= 0 && runs[k].end == x.start && runs[k].val == x.val {
				runs[k].end = x.end
			} else {
				runs = append(runs, x)
			}
		}
		var want []byte
		for k := 1; k < len(runs)-1; k++ {
			want = fmt.Appendf(want, "%s\t%d\t%d\t%d\n", name, runs[k].start, runs[k].end, runs[k].val)
		}
		tt.begin(name, i%4 != 0)
		for _, x := range rs {
			tt.add(x)
		}
		p := tt.done()
		if p.n != min(len(runs), 2) || p.n > 0 && p.first != runs[0] || p.n > 1 && p.last != runs[len(runs)-1] {
			t.Fatal("wrong first or last run")
		}
		got := p.text
		if p.zip == nil {
			small++
			if i%4 != 0 && len(name) <= 200 && len(want) >= 32<<10 {
				t.Fatal("not compressed")
			}
		} else {
			zipped++
			if got = gunzip(t, p.zip); p.text != nil {
				t.Fatal("two texts")
			}
			// the digest is that of the text
			var file bytes.Buffer
			bw := newBGZFWriter(&file, 1)
			hw := newHashWriter(bw)
			hw.Write([]byte("a line\n"))
			if err := hw.writeZipped(p.zip); err != nil {
				t.Fatal(err)
			}
			bw.Close()
			all := append([]byte("a line\n"), want...)
			if hw.sum() != fmt.Sprintf("%x", sha256.Sum256(all)) || hw.n != int64(len(all)) || hw.lines != int64(bytes.Count(all, []byte{'\n'})) {
				t.Fatal("wrong digest")
			}
			if !bytes.Equal(gunzip(t, file.Bytes()), all) {
				t.Fatal("wrong file")
			}
		}
		if !bytes.Equal(got, want) {
			t.Fatalf("%s from %d, %d runs: wrong text", name, first, n)
		}
		freeText(p.text)
	}
	if zipped < 50 || small < 50 {
		t.Fatalf("%d compressed parts, %d others", zipped, small)
	}
}
