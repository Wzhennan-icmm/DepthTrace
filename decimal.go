package main

// Decimal numbers for text output: eight digits at a time.

import (
	"encoding/binary"
	"math/bits"
	"slices"
)

// digits8 returns the eight decimal digits of v < 1e8 as text, the first in
// the lowest byte.
func digits8(v uint32) uint64 {
	x := uint64(v/10000) | uint64(v%10000)<<32
	q := x * 10486 >> 20 & 0x0000007f_0000007f // x / 100 in both halves
	x = q | (x-q*100)<<16
	q = x * 103 >> 10 & 0x000f000f_000f000f // x / 10 in all quarters
	x = q | (x-q*10)<<8
	return x | 0x30303030_30303030
}

// putDec writes v to b, which must have 24 bytes, and returns the number of
// digits.
func putDec(b []byte, v uint64) int {
	if v < 10 {
		b[0] = byte('0' + v)
		return 1
	}
	n := 0
	if v >= 1e8 {
		if v >= 1e16 {
			n = putDec(b, v/1e16)
			v %= 1e16
			binary.LittleEndian.PutUint64(b[n:], digits8(uint32(v/1e8)))
			n += 8
		} else {
			n = putDec(b, v/1e8)
		}
		binary.LittleEndian.PutUint64(b[n:], digits8(uint32(v%1e8)))
		return n + 8
	}
	x := digits8(uint32(v))
	z := bits.TrailingZeros64(x^0x30303030_30303030) &^ 7 // bits of leading zeros
	binary.LittleEndian.PutUint64(b, x>>(z&63))
	return 8 - z>>3
}

// appendDec appends v in decimal.
func appendDec(b []byte, v uint64) []byte {
	n := len(b)
	if cap(b)-n < 24 {
		b = slices.Grow(b, 24)
	}
	return b[:n+putDec(b[n:n+24], v)]
}

// appendInt appends v in decimal.
func appendInt(b []byte, v int64) []byte {
	if v < 0 {
		return appendDec(append(b, '-'), -uint64(v))
	}
	return appendDec(b, uint64(v))
}
