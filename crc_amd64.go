package main

import "hash/crc32"

// crcFold reduces n bytes at p, a multiple of 256, to 16 bytes with the same
// CRC (from state 0). It needs AVX-512 and VPCLMULQDQ: Intel servers since
// Ice Lake, AMD since Zen 4.
//
//go:noescape
func crcFold(p *byte, n int, state uint32, out *[16]byte)

var useFold = useAsm && foldOK()

func foldOK() bool {
	const (
		avx512f  = 1 << 16 // leaf 7, EBX
		avx512dq = 1 << 17
		avx512vl = 1 << 31
		vpclmul  = 1 << 10 // leaf 7, ECX
	)
	if xgetbv()&0xe6 != 0xe6 { // the system saves the ZMM and mask registers
		return false
	}
	_, b, c, _ := cpuid(7, 0)
	return b&(avx512f|avx512dq|avx512vl) == avx512f|avx512dq|avx512vl && c&vpclmul != 0
}

// checksum is crc32.ChecksumIEEE.
func checksum(b []byte) uint32 {
	if !useFold || len(b) < 1024 {
		return crc32.ChecksumIEEE(b)
	}
	n := len(b) &^ 255
	var x [16]byte
	crcFold(&b[0], n, 0xffffffff, &x)
	// 0xffffffff is state 0 for Update, which inverts it
	return crc32.Update(crc32.Update(0xffffffff, crc32.IEEETable, x[:]), crc32.IEEETable, b[n:])
}
