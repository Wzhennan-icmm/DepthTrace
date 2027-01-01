package main

import (
	"io"
	"os"
	"testing"
)

// BenchmarkInflate decompresses blocks of the BAM file named by
// DEPTHTRACE_BENCH_BAM the way a worker does: some in a row, eight at a time.
func BenchmarkInflate(b *testing.B) {
	name := os.Getenv("DEPTHTRACE_BENCH_BAM")
	if name == "" {
		b.Skip("DEPTHTRACE_BENCH_BAM is not set")
	}
	f, err := os.Open(name)
	if err != nil {
		b.Fatal(err)
	}
	defer f.Close()
	st, _ := f.Stat()
	n := min(st.Size(), 64<<20)
	buf := make([]byte, n+inSlack)
	if _, err := f.ReadAt(buf[:n], (st.Size()-n)/2); err != nil && err != io.EOF {
		b.Fatal(err)
	}
	data := buf[:n]
	var jobs []infJob
	p := 0
	for p+18 < len(data) { // the first block of the piece
		if bs, _, err := bgzfHeader(data[p:]); err == nil && p+bs+18 < len(data) {
			if _, _, err := bgzfHeader(data[p+bs:]); err == nil {
				break
			}
		}
		p++
	}
	out := make([]byte, window+useBatch*bgzfMaxBlock)
	total := 0
	for p+18 < len(data) {
		bs, hl, err := bgzfHeader(data[p:])
		if err != nil || p+bs > len(data) {
			break
		}
		if sz := int(le32(data[p+bs-4:])); sz > 0 {
			o := window + len(jobs)%useBatch*bgzfMaxBlock
			jobs = append(jobs, infJob{in: data[p+hl : p+bs-8 : len(buf)], out: out[o : o+sz : o+sz]})
			total += sz
		}
		p += bs
	}
	jobs = jobs[:len(jobs)/useBatch*useBatch]
	if len(jobs) == 0 {
		b.Fatal("no blocks")
	}
	var inf inflater
	b.SetBytes(int64(total))
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		for k := 0; k < len(jobs); k += useBatch {
			inf.decode(jobs[k : k+useBatch])
		}
	}
	b.StopTimer()
	for i := range jobs {
		if jobs[i].err != nil {
			b.Fatal(i, jobs[i].err)
		}
	}
}
