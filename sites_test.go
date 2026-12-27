package main

import (
	"bytes"
	"compress/flate"
	"compress/gzip"
	"fmt"
	"io"
	"math"
	"math/rand"
	"strings"
	"testing"
)

func gunzip(t *testing.T, z []byte) []byte {
	t.Helper()
	if len(z) == 0 {
		return nil
	}
	zr, err := gzip.NewReader(bytes.NewReader(z))
	if err != nil {
		t.Fatal(err)
	}
	out, err := io.ReadAll(zr)
	if err != nil {
		t.Fatal(err)
	}
	return out
}

func testDepths(r *rand.Rand, n int) []int32 {
	d := make([]int32, n)
	top := []int32{1, 40, 40, 300, 9000, 20000, 1 << 30}[r.Intn(7)]
	stay := []int{0, 2, 10, 200}[r.Intn(4)] // how often the depth stays the same
	zero := r.Intn(3) == 0
	v := r.Int31n(top + 1)
	for i := range d {
		if r.Intn(stay+1) == 0 {
			if r.Intn(2) == 0 {
				v = r.Int31n(top + 1)
			} else {
				v = max(v+r.Int31n(5)-2, 0)
			}
			if zero && r.Intn(3) == 0 {
				v = 0
			}
		}
		d[i] = v
	}
	return d
}

// The lines, plain and compressed, must be those of the obvious code.
func TestSites(t *testing.T) {
	r := rand.New(rand.NewSource(9))
	var z siteZip
	names := []string{"1", "chr1", "chrL", "X", "scaffold_12345.1", "NC_000001.11", "HLA-A*01:01:01:01", strings.Repeat("n", 199), strings.Repeat("m", 260)}
	for rep := 0; rep < 1200; rep++ {
		name := names[r.Intn(len(names))]
		n := r.Intn(200)
		if rep%6 == 0 {
			n = r.Intn(30000)
		}
		var pos int64
		switch r.Intn(4) {
		case 0:
			pos = 1 + r.Int63n(20)
		case 1: // the number of digits, or a high digit, changes
			pos = []int64{10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000, 200000000, 1000000000, 2000000000}[r.Intn(11)] - r.Int63n(int64(n)+2)
			pos = max(pos, 1)
		default:
			pos = 1 + r.Int63n(3000000000)
		}
		d := testDepths(r, n)
		for _, zeros := range []bool{true, false} {
			var want bytes.Buffer
			for i, v := range d {
				if v != 0 || zeros {
					fmt.Fprintf(&want, "%s\t%d\t%d\n", name, pos+int64(i), v)
				}
			}
			pre := []byte("before")
			if got := appendSites(append([]byte(nil), pre...), name, pos, d, zeros); !bytes.Equal(got, append(pre, want.Bytes()...)) {
				t.Fatalf("text: name %q pos %d n %d zeros %v", name, pos, n, zeros)
			}
			out := z.add(nil, name, pos, d, zeros)
			if !bytes.Equal(gunzip(t, out), want.Bytes()) {
				t.Fatalf("compressed: name %q pos %d n %d zeros %v", name, pos, n, zeros)
			}
			for p := 0; p < len(out); { // whole BGZF blocks of whole lines
				bs, hl, err := bgzfHeader(out[p:])
				if err != nil {
					t.Fatal(err)
				}
				raw, err := z.testInflate(out[p:p+bs], hl)
				if err != nil || len(raw) > bgzfMaxData || raw[len(raw)-1] != '\n' && len(name) <= 200 {
					t.Fatal("block", err, len(raw))
				}
				p += bs
			}
		}
	}
}

func (z *siteZip) testInflate(blk []byte, hlen int) ([]byte, error) {
	var f inflater
	return f.inflateBlock(blk, hlen, nil, true)
}

// Every kind of data and size must come back from the standard library's
// decoder and from ours.
func TestDeflate(t *testing.T) {
	r := rand.New(rand.NewSource(4))
	var d deflater
	var f inflater
	sizes := []int{0, 1, 2, 3, 4, 5, 7, 8, 9, 20, 100, 1000, 5000, 30000, 65279, 65280, 65535}
	for rep := 0; rep < 6; rep++ {
		for kind := 0; kind < 6; kind++ {
			for _, n := range sizes {
				data := genData(r, kind, n)
				if rep == 5 && n > 10 { // few symbols with extreme frequencies: long codes
					for i := range data {
						data[i] = byte(r.ExpFloat64() * float64(kind+1))
					}
				}
				d.match(data)
				c := d.encode([]byte("x"), data)[1:]
				got, err := io.ReadAll(flate.NewReader(bytes.NewReader(c)))
				if err != nil || !bytes.Equal(got, data) {
					t.Fatalf("kind %d n %d: %v", kind, n, err)
				}
				out := make([]byte, n)
				if err := f.inflate(c, out); err != nil || !bytes.Equal(out, data) {
					t.Fatalf("kind %d n %d, own decoder: %v", kind, n, err)
				}
				if len(c) > n+5 {
					t.Fatalf("kind %d n %d: grew to %d", kind, n, len(c))
				}
			}
		}
	}
}

func TestCodeLengths(t *testing.T) {
	r := rand.New(rand.NewSource(8))
	for rep := 0; rep < 5000; rep++ {
		n := 2 + r.Intn(numLit-1)
		freq := make([]uint32, n)
		for i := range freq {
			switch rep % 4 {
			case 0:
				freq[i] = uint32(r.Intn(4))
			case 1:
				freq[i] = uint32(r.Intn(60000)) >> r.Intn(17)
			case 2: // Fibonacci-like: very long codes without the limit
				if i < 22 {
					freq[i] = 1
					if i > 1 {
						freq[i] = freq[i-1] + freq[i-2]
					}
				}
			case 3:
				if r.Intn(20) == 0 {
					freq[i] = 1 + uint32(r.Intn(100))
				}
			}
		}
		limit := []int{7, 12, 15}[r.Intn(3)]
		if limit == 7 && n > 19 {
			n = 19
			freq = freq[:n]
		}
		lens := make([]uint8, n)
		codeLengths(lens, freq, limit)
		kraft, used := 0, 0
		for i, l := range lens {
			if int(l) > limit || freq[i] > 0 && l == 0 {
				t.Fatalf("symbol %d: length %d, frequency %d", i, l, freq[i])
			}
			if l > 0 {
				kraft += 1 << (15 - l)
				used++
			}
		}
		if kraft != 1<<15 || used < 2 {
			t.Fatalf("not a complete code: %d of %d, %d symbols", kraft, 1<<15, used)
		}
	}
}

func TestAppendFix2(t *testing.T) {
	r := rand.New(rand.NewSource(2))
	check := func(x float64) {
		if got, want := string(appendFix2(nil, x)), fmt.Sprintf("%.2f", x); got != want {
			t.Fatalf("%v: %s, want %s", x, got, want)
		}
		if got, want := string(appendFix(nil, x/100, 4)), fmt.Sprintf("%.4f", x/100); got != want {
			t.Fatalf("%v: %s, want %s", x/100, got, want)
		}
	}
	for _, x := range []float64{0, 0.005, 0.015, 0.125, 0.375, 1.005, 2.675, 99.995, 99.99499999, 100, 1e9 - 0.005, 1e9, 1e12, -1} {
		check(x)
	}
	for i := 0; i < 2000000; i++ {
		switch i % 4 {
		case 0: // like a mean or a percentage
			n := 1 + r.Int63n(5000)
			check(float64(r.Int63n(100*n)) / float64(n))
			check(100 * float64(r.Int63n(n+1)) / float64(n))
		case 1: // ties and their neighbours
			x := float64(r.Int63n(1e8))/100 + 0.005
			check(x)
			check(math.Nextafter(x, 0))
			check(math.Nextafter(x, 1e10))
		case 2: // exact ties
			check(float64(r.Int63n(1e7)) / 8)
		default:
			check(r.Float64() * math.Pow(10, r.Float64()*9))
		}
	}
}
