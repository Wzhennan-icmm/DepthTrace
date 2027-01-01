package main

import (
	"bytes"
	"encoding/binary"
	"fmt"
	"math/rand"
	"runtime"
	"testing"
	"time"
)

// A small rANS encoder for the tests: 4x8 (word 1 byte) and Nx16 (word 2).

// ransFreqs scales counts to a sum of total.
func ransFreqs(c *[256]int, total int) (f [256]int) {
	n, sum, best := 0, 0, 0
	for _, x := range c {
		n += x
	}
	for i, x := range c {
		if x > 0 {
			f[i] = max(1, x*total/n)
			sum += f[i]
			if f[i] > f[best] {
				best = i
			}
		}
	}
	f[best] += total - sum
	return
}

type ransEnc struct {
	word int // bytes
	bits uint
	x    []uint32
	rev  []byte // output from the end
}

func newRansEnc(states, word int, bits uint) *ransEnc {
	e := &ransEnc{word: word, bits: bits, x: make([]uint32, states)}
	for i := range e.x {
		e.x[i] = e.low()
	}
	return e
}

func (e *ransEnc) low() uint32 { return 1 << (31 - 8*e.word) }

func (e *ransEnc) put(j, f, cum int) {
	x := uint64(e.x[j])
	for x >= uint64(e.low())>>e.bits<<(8*e.word)*uint64(f) {
		if e.word == 2 {
			e.rev = append(e.rev, byte(x>>8))
		}
		e.rev = append(e.rev, byte(x))
		x >>= 8 * e.word
	}
	e.x[j] = uint32(x/uint64(f)<<e.bits + x%uint64(f) + uint64(cum))
}

func (e *ransEnc) finish(head []byte) []byte {
	for _, x := range e.x {
		head = binary.LittleEndian.AppendUint32(head, x)
	}
	for i := len(e.rev) - 1; i >= 0; i-- {
		head = append(head, e.rev[i])
	}
	return head
}

func cums(f *[256]int) (c [256]int) {
	x := 0
	for i := range f {
		c[i] = x
		x += f[i]
	}
	return
}

func putUint7(b []byte, v int) []byte {
	if v >= 1<<7 {
		b = append(b, byte(v>>7)|0x80)
	}
	return append(b, byte(v&0x7f))
}

// putAlphabet writes ascending symbols without runs, where that is possible.
func putAlphabet(b []byte, used func(int) bool, each func([]byte, int) []byte) []byte {
	var a []int
	for i := 0; i < 256; i++ {
		if used(i) {
			a = append(a, i)
		}
	}
	for k := 0; k < len(a); {
		b = append(b, byte(a[k]))
		n := 1 // symbols in a row
		for k+n < len(a) && a[k+n] == a[k]+n {
			n++
		}
		if each != nil {
			b = each(b, a[k])
		}
		if n > 1 {
			b = append(b, byte(a[k]+1), byte(n-2))
			if each != nil {
				for i := 1; i < n; i++ {
					b = each(b, a[k]+i)
				}
			}
		}
		k += n
	}
	return append(b, 0)
}

// ransEncode compresses d: kind 8 is 4x8, kind 16 is Nx16 with states
// states.
func ransEncode(d []byte, kind, states, order int) []byte {
	if kind == 8 {
		var h []byte
		itf := func(b []byte, v int) []byte {
			if v >= 1<<7 {
				return append(b, 0x80|byte(v>>8), byte(v))
			}
			return append(b, byte(v))
		}
		e := newRansEnc(4, 1, 12)
		table := func(b []byte, f *[256]int) []byte {
			return putAlphabet(b, func(i int) bool { return f[i] > 0 }, func(b []byte, i int) []byte { return itf(b, f[i]) })
		}
		if order == 0 {
			var c [256]int
			for _, x := range d {
				c[x]++
			}
			f := ransFreqs(&c, 4095)
			cum := cums(&f)
			h = table(h, &f)
			for i := len(d) - 1; i >= 0; i-- {
				e.put(i&3, f[d[i]], cum[d[i]])
			}
		} else {
			q := len(d) / 4
			var c, f, cum [256][256]int
			prev := func(i int) byte {
				if i == 0 || q > 0 && i%q == 0 && i/q < 4 {
					return 0
				}
				return d[i-1]
			}
			for i, x := range d {
				c[prev(i)][x]++
			}
			some := func(i int) bool {
				for _, x := range c[i] {
					if x > 0 {
						return true
					}
				}
				return false
			}
			for i := range c {
				if some(i) {
					f[i] = ransFreqs(&c[i], 4095)
					cum[i] = cums(&f[i])
				}
			}
			h = putAlphabet(h, some, func(b []byte, i int) []byte { return table(b, &f[i]) })
			for i := len(d) - 1; i >= 4*q; i-- {
				e.put(3, f[prev(i)][d[i]], cum[prev(i)][d[i]])
			}
			for i := q - 1; i >= 0; i-- {
				for j := 3; j >= 0; j-- {
					k := i + j*q
					e.put(j, f[prev(k)][d[k]], cum[prev(k)][d[k]])
				}
			}
		}
		h = e.finish(h)
		b := []byte{byte(order)}
		b = binary.LittleEndian.AppendUint32(b, uint32(len(h)))
		b = binary.LittleEndian.AppendUint32(b, uint32(len(d)))
		return append(b, h...)
	}
	flags := byte(nxNoSize)
	if states == 32 {
		flags |= nxN32
	}
	bits := uint(12)
	if order > 0 {
		flags |= nxOrder
		if order == 10 {
			bits = 10
		}
	}
	h := []byte{flags}
	e := newRansEnc(states, 2, bits)
	var all [256]int
	for _, x := range d {
		all[x]++
	}
	if order == 0 {
		f := ransFreqs(&all, 1<<bits)
		cum := cums(&f)
		h = putAlphabet(h, func(i int) bool { return f[i] > 0 }, nil)
		for i := range f {
			if f[i] > 0 {
				h = putUint7(h, f[i])
			}
		}
		for i := len(d) - 1; i >= 0; i-- {
			e.put(i%states, f[d[i]], cum[d[i]])
		}
		return e.finish(h)
	}
	h = append(h, byte(bits<<4))
	q := len(d) / states
	var c, f, cum [256][256]int
	prev := func(i int) byte {
		if i == 0 || q > 0 && i%q == 0 && i/q < states {
			return 0
		}
		return d[i-1]
	}
	for i, x := range d {
		c[prev(i)][x]++
	}
	all[0]++ // the context at the beginning
	h = putAlphabet(h, func(i int) bool { return all[i] > 0 }, nil)
	for i := range c {
		if all[i] == 0 {
			continue
		}
		n := 0
		for _, x := range c[i] {
			n += x
		}
		if n > 0 {
			f[i] = ransFreqs(&c[i], 1<<bits)
			cum[i] = cums(&f[i])
		}
		for j := range f[i] {
			if all[j] > 0 {
				if h = putUint7(h, f[i][j]); f[i][j] == 0 {
					h = append(h, 0)
				}
			}
		}
	}
	for i := len(d) - 1; i >= states*q; i-- {
		e.put(states-1, f[prev(i)][d[i]], cum[prev(i)][d[i]])
	}
	for i := q - 1; i >= 0; i-- {
		for j := states - 1; j >= 0; j-- {
			k := i + j*q
			e.put(j, f[prev(k)][d[k]], cum[prev(k)][d[k]])
		}
	}
	return e.finish(h)
}

// ransData is like quality scores: spread is about the entropy.
func ransData(r *rand.Rand, n int, spread float64, alphabet int) []byte {
	b := make([]byte, n)
	last := 40.0
	for i := range b {
		if r.Intn(8) == 0 {
			last = 40 - r.ExpFloat64()*spread
		}
		v := last - r.ExpFloat64()*spread/2
		b[i] = byte(max(int(v)*alphabet/42, 0))
	}
	return b
}

var ransKinds = []struct{ kind, states, order int }{{8, 4, 0}, {8, 4, 1}, {16, 4, 0}, {16, 4, 1}, {16, 4, 10}, {16, 32, 0}, {16, 32, 1}, {16, 32, 10}}

func ransDecode(m *codecMem, kind int, in []byte, n int) ([]byte, error) {
	m.reset()
	if kind == 8 {
		return m.rans4x8(in, n)
	}
	return m.ransNx16(&crBuf{b: in}, n)
}

func eachRans(t *testing.T, fn func(t *testing.T)) {
	old := useRans
	t.Cleanup(func() { setRans(old) })
	setRans(false)
	t.Run("go", fn)
	if old {
		setRans(true)
		t.Run("asm", fn)
	}
}

func TestRans(t *testing.T) {
	eachRans(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(1))
		var m codecMem
		for _, k := range ransKinds {
			for i := 0; i < 220; i++ {
				n := r.Intn(200)
				if i%4 == 0 {
					n = r.Intn(70000)
				}
				d := ransData(r, n+1, []float64{0.02, 0.5, 3, 12, 30}[r.Intn(5)], []int{2, 42, 94, 255}[r.Intn(4)])
				if i%50 == 1 { // all the same
					d = bytes.Repeat([]byte{byte(i)}, n+1)
				}
				in := ransEncode(d, k.kind, k.states, k.order)
				got, err := ransDecode(&m, k.kind, in, len(d))
				if err != nil || !bytes.Equal(got, d) {
					j := 0
					for j < len(got) && got[j] == d[j] {
						j++
					}
					t.Fatalf("%v, %d bytes: %v, first difference at %d", k, len(d), err, j)
				}
			}
		}
	})
}

// Two blocks at a time give what each gives alone, whatever their sizes.
func TestRansPair(t *testing.T) {
	if !useRans {
		t.Skip("no assembly loops")
	}
	old := pairs8
	yes := func() bool { return true }
	pairs8 = [2]func() bool{yes, yes} // whether this is quicker here or not
	defer func() { pairs8 = old }()
	r := rand.New(rand.NewSource(4))
	var m [3]codecMem
	for i := 0; i < 400; i++ {
		var d, in [2][]byte
		order := i & 1
		for k := range d {
			n := 1 + r.Intn(300)
			if r.Intn(3) > 0 {
				n = 1 + r.Intn(90000)
			}
			d[k] = ransData(r, n, []float64{0.02, 0.5, 3, 12, 30}[r.Intn(5)], []int{2, 42, 94, 255}[r.Intn(4)])
			in[k] = ransEncode(d[k], 8, 4, order)
		}
		damaged := i%5 == 4
		if damaged {
			for j := 0; j < 3; j++ {
				in[1][r.Intn(len(in[1]))] = byte(r.Intn(256))
			}
		}
		for k := range m[:2] {
			m[k].reset()
		}
		a, b, ok := pair4x8(&m[0], in[0], len(d[0]), &m[1], in[1], len(d[1]))
		if damaged {
			m[2].reset()
			w, err := m[2].inflate(4, in[1], len(d[1]))
			if ok && (err != nil || !bytes.Equal(b, w)) || !ok && err == nil {
				t.Fatalf("case %d, damaged: together %v, alone %v", i, ok, err)
			}
			if ok && !bytes.Equal(a, d[0]) {
				t.Fatalf("case %d: the block beside a damaged one is wrong", i)
			}
			continue
		}
		if !ok || !bytes.Equal(a, d[0]) || !bytes.Equal(b, d[1]) {
			t.Fatalf("case %d, order %d, %d and %d bytes: ok %v, equal %v %v", i, order, len(d[0]), len(d[1]), ok, bytes.Equal(a, d[0]), bytes.Equal(b, d[1]))
		}
	}
	in := ransEncode([]byte("some data"), 8, 4, 0)
	if _, _, ok := pair4x8(&m[0], in, 9, &m[1], ransEncode([]byte("some data"), 8, 4, 1), 9); ok {
		t.Fatal("blocks of different orders together")
	}
}

func BenchmarkRansPair(b *testing.B) {
	if !useRans {
		b.Skip("no assembly loops")
	}
	for order, f := range []func(int) bool{tryPairs8, tryPairs8} {
		t := time.Now()
		b.Logf("order %d: two at a time %v, found out in %v", order, f(order), time.Since(t))
	}
	old := pairs8
	yes := func() bool { return true }
	pairs8 = [2]func() bool{yes, yes}
	defer func() { pairs8 = old }()
	r := rand.New(rand.NewSource(1))
	for order := 0; order < 2; order++ {
		d, e := ransData(r, 1500000, 4, 42), ransData(r, 1500000, 4, 42)
		x, y := ransEncode(d, 8, 4, order), ransEncode(e, 8, 4, order)
		b.Run(fmt.Sprintf("4x8/o%d", order), func(b *testing.B) {
			var m [2]codecMem
			b.SetBytes(int64(len(d) + len(e)))
			for i := 0; i < b.N; i++ {
				m[0].reset()
				m[1].reset()
				if _, _, ok := pair4x8(&m[0], x, len(d), &m[1], y, len(e)); !ok {
					b.Fatal("not decoded")
				}
			}
		})
	}
}

// Damaged data give an error or any bytes, the same with both versions.
func TestRansDamaged(t *testing.T) {
	r := rand.New(rand.NewSource(2))
	old := useRans
	t.Cleanup(func() { setRans(old) })
	var m codecMem
	for _, k := range ransKinds {
		for i := 0; i < 300; i++ {
			d := ransData(r, 1+r.Intn(5000), []float64{0.5, 3, 12}[r.Intn(3)], 42)
			in := ransEncode(d, k.kind, k.states, k.order)
			switch i % 3 {
			case 0:
				in = in[:r.Intn(len(in)+1)]
			case 1:
				in[r.Intn(len(in))] ^= 1 << r.Intn(8)
			case 2:
				for j := 0; j < 4; j++ {
					in[r.Intn(len(in))] = byte(r.Intn(256))
				}
			}
			setRans(false)
			a, erra := ransDecode(&m, k.kind, in, len(d))
			a = bytes.Clone(a)
			setRans(old)
			b, errb := ransDecode(&m, k.kind, in, len(d))
			if (erra == nil) != (errb == nil) || !bytes.Equal(a, b) {
				t.Fatalf("%v case %d: %v and %v, equal %v", k, i, erra, errb, bytes.Equal(a, b))
			}
		}
	}
}

func BenchmarkRans(b *testing.B) {
	r := rand.New(rand.NewSource(1))
	old := useRans
	b.Cleanup(func() { setRans(old) })
	for _, k := range ransKinds {
		for _, s := range []float64{0.2, 4} {
			d := ransData(r, 1500000, s, 42)
			in := ransEncode(d, k.kind, k.states, k.order)
			for _, on := range []bool{false, true} {
				if on && !old {
					continue
				}
				b.Run(fmt.Sprintf("%dx%d/o%d/%.1fbits/asm=%v", k.states, k.kind, k.order, float64(len(in))*8/float64(len(d)), on), func(b *testing.B) {
					setRans(on)
					var m codecMem
					b.SetBytes(int64(len(d)))
					for i := 0; i < b.N; i++ {
						if _, err := ransDecode(&m, k.kind, in, len(d)); err != nil {
							b.Fatal(err)
						}
					}
				})
			}
		}
	}
}

// The garbage collector must never see a pointer behind a piece of memory:
// it stops the program if that is where free memory begins.
func TestRansWithGC(t *testing.T) {
	stop, done := make(chan bool), make(chan bool)
	go func() {
		defer close(done)
		for {
			select {
			case <-stop:
				return
			default:
				runtime.GC()
			}
		}
	}()
	eachRans(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(3))
		for _, k := range ransKinds {
			d := ransData(r, 1<<18-window, 1, 42) // fills a whole piece of memory
			in := ransEncode(d, k.kind, k.states, k.order)
			for i := 0; i < 60; i++ {
				m := &codecMem{buf: make([]byte, 1<<18)}
				if got, err := ransDecode(m, k.kind, append(make([]byte, 0, len(in)), in...), len(d)); err != nil || !bytes.Equal(got, d) {
					t.Fatal(k, err)
				}
			}
		}
	})
	close(stop)
	<-done
}
