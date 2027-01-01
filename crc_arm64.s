#include "textflag.h"

// CRC-32 (IEEE) by carry-less multiplication, 128 bytes at a time in eight
// registers; see crc_amd64.s for the method and the constants.

DATA fold128<>+0(SB)/8, $0x1e88ef372
DATA fold128<>+8(SB)/8, $0x14a7fe880
GLOBL fold128<>(SB), RODATA|NOPTR, $16
DATA fold16<>+0(SB)/8, $0x1751997d0
DATA fold16<>+8(SB)/8, $0x0ccaa009e
GLOBL fold16<>(SB), RODATA|NOPTR, $16

// A = A * V31 (both halves) ^ D
#define FOLD(A, D) \
	VPMULL  V31.D1, A.D1, V30.Q1; \
	VPMULL2 V31.D2, A.D2, A.Q1; \
	VEOR    V30.B16, A.B16, A.B16; \
	VEOR    D.B16, A.B16, A.B16

// func crcFold(p *byte, n int, state uint32, out *[16]byte)
TEXT ·crcFold(SB), NOSPLIT, $0-32
	MOVD  p+0(FP), R0
	MOVD  n+8(FP), R1
	MOVWU state+16(FP), R2
	MOVD  out+24(FP), R3
	FLDPQ (R0), (F0, F1)
	FLDPQ 32(R0), (F2, F3)
	FLDPQ 64(R0), (F4, F5)
	FLDPQ 96(R0), (F6, F7)
	FMOVS R2, F16
	VEOR  V16.B16, V0.B16, V0.B16
	MOVD  $fold128<>(SB), R4
	FMOVQ (R4), F31
	ADD   $128, R0, R0
	SUBS  $128, R1, R1
	BEQ   join
	PCALIGN $16
loop:
	FLDPQ (R0), (F16, F17)
	FLDPQ 32(R0), (F18, F19)
	FLDPQ 64(R0), (F20, F21)
	FLDPQ 96(R0), (F22, F23)
	FOLD(V0, V16)
	FOLD(V1, V17)
	FOLD(V2, V18)
	FOLD(V3, V19)
	FOLD(V4, V20)
	FOLD(V5, V21)
	FOLD(V6, V22)
	FOLD(V7, V23)
	ADD   $128, R0, R0
	SUBS  $128, R1, R1
	BNE   loop
join:
	MOVD  $fold16<>(SB), R4
	FMOVQ (R4), F31
	FOLD(V0, V1)
	FOLD(V0, V2)
	FOLD(V0, V3)
	FOLD(V0, V4)
	FOLD(V0, V5)
	FOLD(V0, V6)
	FOLD(V0, V7)
	FMOVQ F0, (R3)
	RET
