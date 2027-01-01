package main

import (
	"bufio"
	"context"
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"strconv"
	"testing"
)

// appendAux appends the optional fields as `samtools view` prints them.
func appendAux(b, a []byte) []byte {
	for {
		t0, t1, typ, v, rest, ok := auxNext(a)
		if !ok {
			return b
		}
		a = rest
		b = append(b, '\t', t0, t1, ':')
		num := func(typ byte, v []byte) []byte {
			if typ == 'f' {
				f := math.Float32frombits(binary.LittleEndian.Uint32(v))
				return strconv.AppendFloat(b, float64(f), 'g', 6, 64)
			}
			n, _ := auxInt(typ, v)
			return strconv.AppendInt(b, n, 10)
		}
		switch typ {
		case 'A':
			b = append(b, 'A', ':', v[0])
		case 'Z', 'H':
			b = append(append(b, typ, ':'), v[:len(v)-1]...)
		case 'B':
			b = append(b, 'B', ':', v[0])
			sz := map[byte]int{'c': 1, 'C': 1, 's': 2, 'S': 2, 'i': 4, 'I': 4, 'f': 4}[v[0]]
			for p := 5; p+sz <= len(v); p += sz {
				b = append(b, ',')
				b = num(v[0], v[p:p+sz])
			}
		case 'f':
			b = append(b, 'f', ':')
			b = num(typ, v)
		default:
			b = append(b, 'i', ':')
			b = num(typ, v)
		}
	}
}

// TestCramDump writes a CRAM (or BAM) file as SAM text, for comparisons with
// samtools: CRAM=in REF=ref.fa OUT=out NEED=mask go test -run CramDump
func TestCramDump(t *testing.T) {
	in := os.Getenv("CRAM")
	if in == "" {
		t.Skip("CRAM is not set")
	}
	inputRefPath = os.Getenv("REF")
	bf, err := OpenBam(in)
	if err != nil {
		t.Fatal(err)
	}
	f, err := os.Create(os.Getenv("OUT"))
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	w := bufio.NewWriterSize(f, 1<<20)
	defer w.Flush()
	if os.Getenv("INDEX") != "" {
		ix, err := bf.BuildIndex(context.Background(), 2, nil)
		if err != nil {
			t.Fatal(err)
		}
		for _, e := range ix.crai {
			fmt.Fprintf(w, "%d\t%d\t%d\t%d\t%d\t%d\n", e.tid, e.start, e.span, e.cont, e.rel, e.size)
		}
		return
	}
	if os.Getenv("BLOCKS") != "" { // number and size of the blocks by compression method
		n, size := map[byte]int{}, map[byte]int{}
		c := bf.cram
		err := c.eachContainer(c.first, func(h *cramCont) (bool, error) {
			b := make([]byte, h.next-h.data)
			if _, err := bf.f.ReadAt(b, h.data); err != nil {
				return false, err
			}
			for r := (&crBuf{b: b}); r.p < len(b); {
				k, err := c.block(r)
				if err != nil {
					return false, err
				}
				n[k.method]++
				size[k.method] += len(k.comp)
			}
			return true, nil
		})
		fmt.Fprintln(w, n, size, err)
		return
	}
	need := cnAll
	if s := os.Getenv("NEED"); s != "" {
		n, _ := strconv.Atoi(s)
		need = cramNeed(n)
	}
	var b []byte
	each := func(rec []byte, _, _ uint64) bool {
		cig, ok := recordCigar(rec)
		if !ok {
			t.Fatal("CIGAR")
		}
		b = appendSAMFields(b[:0], rec, cig, bf.Refs)
		b = appendAux(b, auxData(rec))
		w.Write(append(b, '\n'))
		return true
	}
	if bf.cram != nil {
		err = bf.cramScanAll(context.Background(), bf.FirstVoff, 2, nil, need, each)
	} else {
		err = bf.parallelScan(context.Background(), bf.FirstVoff, 2, nil, each)
	}
	if err != nil {
		t.Fatal(err)
	}
}
