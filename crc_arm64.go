package main

import (
	"encoding/binary"
	"hash/crc32"
	"os"
	"runtime"
)

// crcFold reduces n bytes at p, a multiple of 128, to 16 bytes with the same
// CRC (from state 0). It needs the PMULL instructions, which every Apple
// processor and nearly every ARM server has.
//
//go:noescape
func crcFold(p *byte, n int, state uint32, out *[16]byte)

var useFold = useAsm && pmull()

func pmull() bool {
	switch runtime.GOOS {
	case "darwin":
		return true
	case "linux":
		// the auxiliary vector: AT_HWCAP (16), HWCAP_PMULL (bit 4)
		b, _ := os.ReadFile("/proc/self/auxv")
		for ; len(b) >= 16; b = b[16:] {
			if binary.LittleEndian.Uint64(b) == 16 {
				return binary.LittleEndian.Uint64(b[8:])>>4&1 != 0
			}
		}
	}
	return false
}

// checksum is crc32.ChecksumIEEE. That takes 8 bytes at a time, each step
// waiting for the one before.
func checksum(b []byte) uint32 {
	if !useFold || len(b) < 1024 {
		return crc32.ChecksumIEEE(b)
	}
	n := len(b) &^ 127
	var x [16]byte
	crcFold(&b[0], n, 0xffffffff, &x)
	// 0xffffffff is state 0 for Update, which inverts it
	return crc32.Update(crc32.Update(0xffffffff, crc32.IEEETable, x[:]), crc32.IEEETable, b[n:])
}
