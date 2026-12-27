#include "textflag.h"

// CRC-32 (IEEE) by carry-less multiplication, 256 bytes at a time in four
// 512-bit registers. K. V. Gopal et al., "Fast CRC Computation for Generic
// Polynomials Using PCLMULQDQ Instruction", Intel, 2009. The constants are
// x^(d+32) and x^(d-32) mod P, bit-reflected, for a distance of d bits.

DATA fold256<>+0(SB)/8, $0x11542778a
DATA fold256<>+8(SB)/8, $0x1322d1430
GLOBL fold256<>(SB), RODATA|NOPTR, $16
DATA fold64<>+0(SB)/8, $0x154442bd4
DATA fold64<>+8(SB)/8, $0x1c6e41596
GLOBL fold64<>(SB), RODATA|NOPTR, $16
DATA fold16<>+0(SB)/8, $0x1751997d0
DATA fold16<>+8(SB)/8, $0x0ccaa009e
GLOBL fold16<>(SB), RODATA|NOPTR, $16

// A = A * K (both halves) ^ D
#define FOLDZ(A, K, D) \
	VPCLMULQDQ $0x00, K, A, Z8; \
	VPCLMULQDQ $0x11, K, A, A; \
	VPTERNLOGQ $0x96, D, Z8, A

#define FOLDX(A, K, D) \
	VPCLMULQDQ $0x00, K, A, X8; \
	VPCLMULQDQ $0x11, K, A, A; \
	VPXOR X8, A, A; \
	VPXOR D, A, A

// func crcFold(p *byte, n int, state uint32, out *[16]byte)
TEXT ·crcFold(SB), NOSPLIT, $0-32
	MOVQ p+0(FP), SI
	MOVQ n+8(FP), CX
	MOVL state+16(FP), AX
	MOVQ out+24(FP), DI
	VMOVDQU64 (SI), Z0
	VMOVDQU64 64(SI), Z1
	VMOVDQU64 128(SI), Z2
	VMOVDQU64 192(SI), Z3
	VMOVD AX, X4
	VPXORQ Z4, Z0, Z0
	VBROADCASTI32X4 fold256<>(SB), Z7
	ADDQ $256, SI
	SUBQ $256, CX
	JEQ  join
loop:
	FOLDZ(Z0, Z7, (SI))
	FOLDZ(Z1, Z7, 64(SI))
	FOLDZ(Z2, Z7, 128(SI))
	FOLDZ(Z3, Z7, 192(SI))
	ADDQ $256, SI
	SUBQ $256, CX
	JNE  loop
join:
	VBROADCASTI32X4 fold64<>(SB), Z7
	FOLDZ(Z0, Z7, Z1)
	FOLDZ(Z0, Z7, Z2)
	FOLDZ(Z0, Z7, Z3)
	VMOVDQU fold16<>(SB), X7
	VEXTRACTI32X4 $1, Z0, X1
	VEXTRACTI32X4 $2, Z0, X2
	VEXTRACTI32X4 $3, Z0, X3
	FOLDX(X0, X7, X1)
	FOLDX(X0, X7, X2)
	FOLDX(X0, X7, X3)
	VMOVDQU X0, (DI)
	VZEROUPPER
	RET
