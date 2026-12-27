package main

import (
	"hash/crc32"
	"math/rand"
	"testing"
)

func TestChecksum(t *testing.T) {
	r := rand.New(rand.NewSource(1))
	b := make([]byte, 70000)
	r.Read(b)
	for i := 0; i < 20000; i++ {
		n := r.Intn(5000)
		if i%20 == 0 {
			n = r.Intn(65536)
		}
		o := r.Intn(len(b) - n + 1)
		if got, want := checksum(b[o:o+n]), crc32.ChecksumIEEE(b[o:o+n]); got != want {
			t.Fatalf("%d bytes at %d: %08x, want %08x", n, o, got, want)
		}
	}
	for n := 0; n <= 2100; n++ {
		if checksum(b[1:1+n]) != crc32.ChecksumIEEE(b[1:1+n]) {
			t.Fatalf("%d bytes", n)
		}
	}
}

func BenchmarkChecksum(b *testing.B) {
	p := make([]byte, 65280)
	b.Run("std", func(b *testing.B) {
		b.SetBytes(65280)
		for i := 0; i < b.N; i++ {
			crc32.ChecksumIEEE(p)
		}
	})
	b.Run("own", func(b *testing.B) {
		b.SetBytes(65280)
		for i := 0; i < b.N; i++ {
			checksum(p)
		}
	})
}
