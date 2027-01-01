package main

import (
	"bytes"
	"os"
	"testing"
)

// BenchmarkScores decodes the blocks of base qualities of the CRAM file named
// by DEPTHTRACE_BENCH_CRAM that are compressed with rANS 4x8, one by one and
// two at a time.
func BenchmarkScores(b *testing.B) {
	name := os.Getenv("DEPTHTRACE_BENCH_CRAM")
	if name == "" {
		b.Skip("DEPTHTRACE_BENCH_CRAM is not set")
	}
	bf, err := OpenBam(name)
	if err != nil {
		b.Fatal(err)
	}
	defer bf.Close()
	var blks [2][]*cramBlock // by order
	var size [2]int64
	it := bf.cram.iter(0)
	for n := 0; n < 40; n++ {
		s, ok, err := it.step()
		if err != nil {
			b.Fatal(err)
		}
		if !ok {
			break
		}
		o, err := bf.cram.open(s, cnQual)
		if err != nil {
			b.Fatal(err)
		}
		if q := o.scores(); q != nil {
			c := *q
			c.comp = bytes.Clone(q.comp)
			k := c.comp[0] & 1
			blks[k] = append(blks[k], &c)
			size[k] += int64(c.raw)
		}
		o.drop()
	}
	old := pairs8
	yes := func() bool { return true }
	pairs8 = [2]func() bool{yes, yes}
	defer func() { pairs8 = old }()
	for k, bl := range blks {
		if len(bl) < 2 {
			continue
		}
		bl = bl[:len(bl)&^1]
		var total, comp int64
		for _, x := range bl {
			total += int64(x.raw)
			comp += int64(len(x.comp))
		}
		var m [2]codecMem
		b.Run([]string{"o0", "o1"}[k]+"/one", func(b *testing.B) {
			b.SetBytes(total)
			b.ReportMetric(8*float64(comp)/float64(total), "bits")
			for i := 0; i < b.N; i++ {
				for _, x := range bl {
					m[0].reset()
					if _, err := m[0].inflate(4, x.comp, x.raw); err != nil {
						b.Fatal(err)
					}
				}
			}
		})
		b.Run([]string{"o0", "o1"}[k]+"/two", func(b *testing.B) {
			b.SetBytes(total)
			for i := 0; i < b.N; i++ {
				for j := 0; j < len(bl); j += 2 {
					m[0].reset()
					m[1].reset()
					if _, _, ok := pair4x8(&m[0], bl[j].comp, bl[j].raw, &m[1], bl[j+1].comp, bl[j+1].raw); !ok {
						b.Fatal("not decoded")
					}
				}
			}
		})
	}
}
