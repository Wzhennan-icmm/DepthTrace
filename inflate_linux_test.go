package main

import (
	"bytes"
	"hash/crc32"
	"math/rand"
	"syscall"
	"testing"
	"unsafe"
)

// guarded returns n bytes that end right before an inaccessible page.
func guarded(t *testing.T, n int) []byte {
	const page = 4096
	size := (n+page-1)/page*page + page
	m, err := syscall.Mmap(-1, 0, size, syscall.PROT_READ|syscall.PROT_WRITE, syscall.MAP_ANON|syscall.MAP_PRIVATE)
	if err != nil {
		t.Skip(err)
	}
	t.Cleanup(func() { syscall.Munmap(m) })
	if err := syscall.Mprotect(m[size-page:], syscall.PROT_NONE); err != nil {
		t.Skip(err)
	}
	return m[size-page-n : size-page : size-page]
}

// TestInflateBounds puts inaccessible pages right behind the slack of the
// input and behind the output, and 32 KiB of readable memory before it (after
// another such page): valid and damaged blocks must stay within them.
func TestInflateBounds(t *testing.T) {
	eachLoop(t, func(t *testing.T) {
		r := rand.New(rand.NewSource(3))
		var z inflater
		const maxOut = 65536
		inMem := guarded(t, 80000+inSlack)
		outMem := guarded(t, window+maxOut)
		if uintptr(unsafe.Pointer(&outMem[0]))%4096 != 0 {
			t.Fatal("not aligned")
		}
		for rep := 0; rep < 4000; rep++ {
			size := maxOut
			if rep%3 == 0 {
				size = r.Intn(maxOut + 1)
			}
			d := genData(r, r.Intn(6), size)
			c := deflate(d, testLevels[r.Intn(len(testLevels))])
			if len(c) > 80000 {
				continue
			}
			in := inMem[len(inMem)-inSlack-len(c) : len(inMem)-inSlack]
			copy(in, c)
			// what follows can look like valid codes: repeat the data
			for p := len(inMem) - inSlack; p < len(inMem); {
				p += copy(inMem[p:], in)
			}
			bad := rep%2 == 1
			if bad {
				if rep%4 == 1 {
					in[r.Intn(len(in))] ^= byte(1 + r.Intn(255))
				} else {
					r.Read(in[len(in)/2+r.Intn(len(in)-len(in)/2):])
				}
			}
			out := outMem[len(outMem)-size:]
			j := []infJob{{in: in, out: out, crc: crc32.ChecksumIEEE(d), check: true}}
			z.decode(j)
			if ok := j[0].err == nil && bytes.Equal(out, d); !ok && !bad {
				t.Fatalf("block of %d bytes: %v", size, j[0].err)
			} else if j[0].err == nil && !bytes.Equal(out, d) {
				t.Fatal("wrong output accepted")
			}
		}
	})
}
