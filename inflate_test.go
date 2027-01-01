package main

import (
	"bytes"
	"compress/flate"
	"encoding/binary"
	"fmt"
	"hash/crc32"
	"io"
	"math/rand"
	"os"
	"path/filepath"
	"testing"
	"time"
)

func genData(r *rand.Rand, kind, n int) []byte {
	b := make([]byte, n)
	switch kind {
	case 0: // random
		r.Read(b)
	case 1: // zeros
	case 2: // text-like
		words := []string{"chr1", "\t", "ACGT", "60M", "NM:i:0", "\n", "GATTACA", "IIIIII", "read_", "1234"}
		var buf bytes.Buffer
		for buf.Len() < n {
			buf.WriteString(words[r.Intn(len(words))])
		}
		copy(b, buf.Bytes())
	case 3: // runs with short periods (dist < 8 copies)
		for i := 0; i < n; {
			p := 1 + r.Intn(7)
			l := 1 + r.Intn(300)
			for j := 0; j < l && i < n; j++ {
				b[i] = byte('A' + (j % p))
				i++
			}
		}
	case 4: // low-entropy bytes (long Huffman codes)
		for i := range b {
			x := r.ExpFloat64() * 6
			if x > 255 {
				x = 255
			}
			b[i] = byte(x)
		}
	case 5: // mixture
		for i := 0; i < n; {
			l := 1 + r.Intn(2000)
			k := r.Intn(4)
			for j := 0; j < l && i < n; j++ {
				switch k {
				case 0:
					b[i] = byte(r.Intn(256))
				case 1:
					b[i] = 'F'
				case 2:
					b[i] = "ACGT"[r.Intn(4)]
				default:
					if i > 100 {
						b[i] = b[i-1-r.Intn(100)]
					}
				}
				i++
			}
		}
	}
	return b
}

// eachLoop runs f with the assembly loops (if the processor has them), in
// all the ways that loopTuner tries, and with the portable ones.
func eachLoop(t *testing.T, f func(t *testing.T)) {
	old, oldSimd, oldKinds, oldPick := useAsm, useSimd, loops.kinds, loops.pick.Load()
	defer func() {
		useAsm, useSimd, loops.kinds = old, oldSimd, oldKinds
		loops.pick.Store(oldPick)
	}()
	loops.pick.Store(0) // tests before this one may have decided on another way
	if old {
		for _, k := range loopKinds() {
			loops.kinds = []loopKind{k}
			t.Run(fmt.Sprintf("asm%d", k.lanes), f)
		}
	}
	useAsm, useSimd = false, false
	t.Run("go", f)
}

func deflate(data []byte, level int) []byte {
	var b bytes.Buffer
	fw, _ := flate.NewWriter(&b, level)
	fw.Write(data)
	fw.Close()
	return b.Bytes()
}

var testLevels = []int{flate.HuffmanOnly, flate.NoCompression, 1, 2, 4, 6, 9}

func TestInflateAgainstStdlib(t *testing.T) {
	eachLoop(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(42))
		var z inflater
		count := 0
		for kind := 0; kind < 6; kind++ {
			for _, n := range []int{0, 1, 2, 7, 71, 72, 73, 100, 1000, 30000, 65280, 65536, 200000} {
				for _, lv := range testLevels {
					for rep := 0; rep < 2; rep++ {
						data := genData(r, kind, n)
						out := make([]byte, len(data))
						if err := z.inflate(deflate(data, lv), out); err != nil || !bytes.Equal(out, data) {
							t.Fatalf("kind %d n %d level %d: %v", kind, n, lv, err)
						}
						count++
					}
				}
			}
		}
		t.Logf("%d streams verified", count)
	})
}

// testBatch lays out blocks as the BAM reader does: inputs one after the
// other with slack behind the last, outputs one after the other.
type testBatch struct {
	jobs []infJob
	want [][]byte
	mem  []byte // window, outputs, guard bytes
}

const guardBytes = 100

func newTestBatch(r *rand.Rand, n, maxSize int) *testBatch {
	b := &testBatch{}
	var ins [][]byte
	total, inTotal := 0, 0
	for i := 0; i < n; i++ {
		size := r.Intn(maxSize + 1)
		if r.Intn(8) == 0 {
			size = r.Intn(100)
		}
		d := genData(r, r.Intn(6), size)
		c := deflate(d, testLevels[r.Intn(len(testLevels))])
		b.want = append(b.want, d)
		ins = append(ins, c)
		total += len(d)
		inTotal += len(c)
	}
	in := make([]byte, inTotal+inSlack)
	r.Read(in)
	b.mem = make([]byte, window+total+guardBytes)
	for i := range b.mem {
		b.mem[i] = 0xA5
	}
	o, p := window, 0
	for i, c := range ins {
		copy(in[p:], c)
		out := b.mem[o : o+len(b.want[i])]
		b.jobs = append(b.jobs, infJob{in: in[p : p+len(c)], out: out, crc: crc32.ChecksumIEEE(b.want[i]), check: true})
		p += len(c)
		o += len(out)
	}
	return b
}

func (b *testBatch) check(t *testing.T, corrupt map[int]bool) {
	t.Helper()
	for i := range b.jobs {
		j := &b.jobs[i]
		if !corrupt[i] && (j.err != nil || !bytes.Equal(j.out, b.want[i])) {
			t.Fatalf("block %d of %d (%d bytes): %v", i, len(b.jobs), len(j.out), j.err)
		}
		if corrupt[i] && j.err == nil && !bytes.Equal(j.out, b.want[i]) {
			t.Fatalf("block %d: wrong output accepted", i)
		}
	}
	for _, x := range b.mem[len(b.mem)-guardBytes:] {
		if x != 0xA5 {
			t.Fatal("wrote past the end of the output")
		}
	}
	for _, x := range b.mem[:window] {
		if x != 0xA5 {
			t.Fatal("wrote before the output")
		}
	}
}

func TestInflateBatch(t *testing.T) {
	eachLoop(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(1))
		var z inflater
		for rep := 0; rep < 150; rep++ {
			b := newTestBatch(r, 1+r.Intn(20), []int{65280, 65536, 3000, 300}[rep%4])
			z.decode(b.jobs)
			b.check(t, nil)
		}
	})
}

// A damaged block must be reported, and must not disturb the blocks decoded
// at the same time.
func TestInflateCorrupt(t *testing.T) {
	eachLoop(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(7))
		var z inflater
		found := 0
		for rep := 0; rep < 400; rep++ {
			b := newTestBatch(r, 1+r.Intn(12), []int{65536, 20000, 2000}[rep%3])
			bad := map[int]bool{}
			for k := 0; k < 1+r.Intn(3); k++ {
				i := r.Intn(len(b.jobs))
				in := b.jobs[i].in
				for m := 0; m < 1+r.Intn(4); m++ {
					in[r.Intn(len(in))] ^= byte(1 + r.Intn(255))
				}
				if r.Intn(4) == 0 {
					r.Read(in[r.Intn(len(in)):])
				}
				bad[i] = true
			}
			z.decode(b.jobs)
			b.check(t, bad)
			for i := range bad {
				if b.jobs[i].err != nil {
					found++
				}
			}
		}
		if found == 0 {
			t.Fatal("no corruption found")
		}
		t.Logf("%d damaged blocks reported", found)
		// a wrong output size must be rejected
		for i := 0; i < 300; i++ {
			data := genData(r, i%6, 11+r.Intn(20000))
			c := deflate(data, 6)
			if err := z.inflate(c, make([]byte, len(data)-1)); err == nil {
				t.Fatal("short output buffer accepted")
			}
			if err := z.inflate(c, make([]byte, len(data)+1)); err == nil {
				t.Fatal("long output buffer accepted")
			}
			if err := z.inflate(c[:r.Intn(len(c))], make([]byte, len(data))); err == nil {
				t.Fatal("truncated input accepted")
			}
		}
	})
}

// TestInflateZlibBlocks decodes blocks produced by C zlib (written by the
// Python benchmark generator) if they are present.
func TestInflateZlibBlocks(t *testing.T) {
	data, err := os.ReadFile("../bench/blocks.bin")
	if err != nil {
		t.Skip("no zlib blocks")
	}
	raw, _ := os.ReadFile("../bench/raw.bin")
	var z inflater
	off := 0
	for p := 0; p < len(data); {
		n := int(binary.LittleEndian.Uint32(data[p:]))
		p += 4
		want := raw[off:min(off+65280, len(raw))]
		out := make([]byte, len(want))
		if err := z.inflate(append(data[p:p+n:p+n], make([]byte, 8)...), out); err != nil || !bytes.Equal(out, want) {
			t.Fatalf("zlib block at %d: %v", p, err)
		}
		p += n
		off += len(want)
	}
}

func TestInflateSpeed(t *testing.T) {
	data, err := os.ReadFile("../bench/blocks.bin")
	if err != nil {
		t.Skip("no zlib blocks")
	}
	var blocks [][]byte
	for p := 0; p < len(data); {
		n := int(binary.LittleEndian.Uint32(data[p:]))
		p += 4
		blocks = append(blocks, append(data[p:p+n:p+n], make([]byte, 8)...))
		p += n
	}
	out := make([]byte, 65280)
	var z inflater
	best := 0.0
	for rep := 0; rep < 3; rep++ {
		t0 := time.Now()
		total := 0
		for _, b := range blocks {
			if err := z.inflate(b, out); err != nil {
				// last block may be shorter
				o2 := make([]byte, 65536)
				fr := flate.NewReader(bytes.NewReader(b))
				m, _ := io.ReadFull(fr, o2)
				if err := z.inflate(b, out[:m]); err != nil {
					t.Fatal(err)
				}
				total += m
				continue
			}
			total += len(out)
		}
		mbps := float64(total) / time.Since(t0).Seconds() / 1e6
		if mbps > best {
			best = mbps
		}
	}
	t.Logf("fast inflate: %.0f MB/s", best)
}

// TestInflateSpeedBAM measures the decoder on real BGZF blocks:
// DEPTHTRACE_BENCH_BAM=file.bam go test -run InflateSpeedBAM -v
func TestInflateSpeedBAM(t *testing.T) {
	path := os.Getenv("DEPTHTRACE_BENCH_BAM")
	if path == "" {
		t.Skip("set DEPTHTRACE_BENCH_BAM")
	}
	f, err := os.Open(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	buf := make([]byte, 64<<20+inSlack)
	n, _ := io.ReadFull(f, buf[:64<<20])
	buf = buf[:n]
	type blk struct {
		data []byte
		hlen int
		size int
	}
	var blocks []blk
	for p := 0; p+28 <= len(buf); {
		bsize, hlen, err := bgzfHeader(buf[p:])
		if err != nil || p+bsize > len(buf) {
			break
		}
		isize := int(binary.LittleEndian.Uint32(buf[p+bsize-4:]))
		blocks = append(blocks, blk{buf[p : p+bsize], hlen, isize})
		p += bsize
	}
	const batch = 16
	mem := make([]byte, window+batch*bgzfMaxBlock)
	var z inflater
	old := useAsm
	defer func() { useAsm = old }()
	for _, asm := range []bool{true, false} {
		if asm && !old {
			continue
		}
		useAsm = asm
		best, total := 0.0, 0
		for rep := 0; rep < 7; rep++ {
			t0 := time.Now()
			total = 0
			for i := 0; i < len(blocks); i += batch {
				var jobs [batch]infJob
				n, o := 0, window
				for _, b := range blocks[i:min(i+batch, len(blocks))] {
					jobs[n] = infJob{in: b.data[b.hlen : len(b.data)-8], out: mem[o : o+b.size], crc: binary.LittleEndian.Uint32(b.data[len(b.data)-8:]), check: true}
					o += b.size
					n++
				}
				z.decode(jobs[:n])
				for k := range jobs[:n] {
					if jobs[k].err != nil {
						t.Fatal(jobs[k].err)
					}
				}
				total += o - window
			}
			best = max(best, float64(total)/time.Since(t0).Seconds()/1e6)
		}
		t.Logf("%s: %d blocks, %.1f MB out, asm=%v: best %.0f MB/s with CRC-32", filepath.Base(path), len(blocks), float64(total)/1e6, asm, best)
	}
}
