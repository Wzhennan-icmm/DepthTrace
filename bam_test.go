package main

import (
	"bytes"
	"context"
	"math/rand"
	"os"
	"path/filepath"
	"sort"
	"testing"
	"time"
)

// Records of all sizes, some much longer than a batch of blocks, come out of
// both readers as they went in, from any of them on.
func TestLongRecords(t *testing.T) {
	t.Run("any blocks", func(t *testing.T) { testLongRecords(t, false) })
	// as htslib writes them: a record that does not fit starts a new block
	t.Run("blocks of whole records", func(t *testing.T) { testLongRecords(t, true) })
}

func testLongRecords(t *testing.T, whole bool) {
	r := rand.New(rand.NewSource(7))
	raw := append([]byte("BAM\x01"), le32b(0)...)
	raw = append(append(append(append(raw, le32b(1)...), le32b(4)...), "ref\x00"...), le32b(1<<28)...)
	sizes := []int{40, 200, 70 << 10, 3 << 20, 50, 1<<20 + 5, 40, 600 << 10, 64, 48 << 20, 100, 2 << 20, 2 << 20, 2 << 20, 300}
	for i := 0; i < 300; i++ {
		sizes = append(sizes, 36+r.Intn(1000))
	}
	var starts []int
	filler := make([]byte, 1<<16)
	r.Read(filler)
	for i, n := range sizes {
		starts = append(starts, len(raw))
		rec := mkRec(60, 0, []uint32{op(100, 'M')}, 0, nil)
		copy(rec[4:], le32b(uint32(i)*100))
		for k := i; len(rec) < n; k++ {
			rec = append(rec, filler[k*7919%len(filler):]...)
		}
		rec = rec[:max(n, 40)]
		raw = append(append(raw, le32b(uint32(len(rec)))...), rec...)
	}
	end := len(raw)
	var z []byte
	var blocks [][2]int // offsets in raw and z
	for p := 0; p < end; {
		k := min(bgzfMaxData, end-p)
		if whole {
			// up to the last start of a record in reach, if there is one
			i := sort.SearchInts(starts, p+k+1) - 1
			if i >= 0 && starts[i] > p && p+k < end {
				k = starts[i] - p
			}
		} else if r.Intn(5) == 0 {
			k = min(1+r.Intn(5000), end-p)
		}
		blocks = append(blocks, [2]int{p, len(z)})
		z = append(z, compressBGZFBlock(raw[p:p+k], 1)...)
		p += k
	}
	z = append(z, bgzfEOF...)
	path := filepath.Join(t.TempDir(), "long.bam")
	if err := os.WriteFile(path, z, 0o644); err != nil {
		t.Fatal(err)
	}
	bf, err := OpenBam(path)
	if err != nil {
		t.Fatal(err)
	}
	defer bf.Close()
	voff := func(p int) uint64 {
		k := len(blocks) - 1
		for blocks[k][0] > p {
			k--
		}
		return uint64(blocks[k][1])<<16 | uint64(p-blocks[k][0])
	}
	check := func(what string, i int, rec []byte, v uint64) bool {
		if i >= len(starts) || v != voff(starts[i]) || !bytes.Equal(rec, raw[starts[i]+4:starts[i]+4+len(rec)]) || len(rec) != int(le32(raw[starts[i]:])) {
			t.Errorf("%s: record %d is wrong", what, i)
			return false
		}
		return true
	}
	t0 := time.Now()
	for _, from := range []int{0, 1, 2, 3, 5, 9, 10, 14, 200, len(starts) - 1} {
		for _, to := range []int{from + 1, min(from+7, len(starts)), len(starts)} {
			stop := ^uint64(0)
			if to < len(starts) {
				stop = voff(starts[to])
			}
			rr := newRecordReader(bf.f, bf.Size)
			i := from
			if err := rr.scan(voff(starts[from]), stop, func(rec []byte, v uint64) bool {
				i++
				return check("scan", i-1, rec, v)
			}); err != nil || i != to {
				t.Fatalf("scan of records %d to %d: %d, %v", from, to, i, err)
			}
		}
	}
	if d := time.Since(t0); d > 30*time.Second {
		t.Errorf("long records take %v", d)
	}
	i := 0
	if err := bf.parallelScan(context.Background(), bf.FirstVoff, 3, nil, func(rec []byte, beg, end uint64) bool {
		i++
		return check("parallelScan", i-1, rec, beg)
	}); err != nil || i != len(starts) {
		t.Fatalf("parallelScan: %d records, %v", i, err)
	}
}
