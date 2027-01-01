#include "textflag.h"

// AVX2 kernels for per-base depth (simd.go describes what they compute).

DATA ones<>+0(SB)/4, $7
DATA ones<>+4(SB)/4, $7
DATA ones<>+8(SB)/4, $7
DATA ones<>+12(SB)/4, $7
DATA ones<>+16(SB)/4, $7
DATA ones<>+20(SB)/4, $7
DATA ones<>+24(SB)/4, $7
DATA ones<>+28(SB)/4, $7
GLOBL ones<>(SB), RODATA|NOPTR, $32

// Y1 = prefix sums of the eight int32 in Y1; clobbers Y2
#define PREFIX8 \
	VPSLLDQ $4, Y1, Y2; \
	VPADDD Y2, Y1, Y1; \
	VPSLLDQ $8, Y1, Y2; \
	VPADDD Y2, Y1, Y1; \
	VPERM2I128 $0x08, Y1, Y1, Y2; \
	VPSHUFD $0xFF, Y2, Y2; \
	VPADDD Y2, Y1, Y1

// add the eight depths in Y1 to the statistics: Y4 sum, Y5 minus the number
// of zeros, Y6 minimum, Y7 maximum; Y8 = 0, Y9 = low halves; clobbers Y2, Y3
#define STATS8 \
	VPAND  Y9, Y1, Y2; \
	VPSRLQ $32, Y1, Y3; \
	VPADDQ Y2, Y4, Y4; \
	VPADDQ Y3, Y4, Y4; \
	VPCMPEQD Y8, Y1, Y2; \
	VPADDD Y2, Y5, Y5; \
	VPMINUD Y1, Y6, Y6; \
	VPMAXUD Y1, Y7, Y7

// store the statistics at DI: sum uint64, zeros uint32, min, max uint32
#define STORESTATS \
	VEXTRACTI128 $1, Y4, X2; \
	VPADDQ X2, X4, X4; \
	VPSHUFD $0x4E, X4, X2; \
	VPADDQ X2, X4, X4; \
	VMOVQ  X4, 0(DI); \
	VEXTRACTI128 $1, Y5, X2; \
	VPADDD X2, X5, X5; \
	VPSHUFD $0x4E, X5, X2; \
	VPADDD X2, X5, X5; \
	VPSHUFD $0xB1, X5, X2; \
	VPADDD X2, X5, X5; \
	VMOVD  X5, AX; \
	NEGL   AX; \
	MOVL   AX, 8(DI); \
	VEXTRACTI128 $1, Y6, X2; \
	VPMINUD X2, X6, X6; \
	VPSHUFD $0x4E, X6, X2; \
	VPMINUD X2, X6, X6; \
	VPSHUFD $0xB1, X6, X2; \
	VPMINUD X2, X6, X6; \
	VMOVD  X6, 12(DI); \
	VEXTRACTI128 $1, Y7, X2; \
	VPMAXUD X2, X7, X7; \
	VPSHUFD $0x4E, X7, X2; \
	VPMAXUD X2, X7, X7; \
	VPSHUFD $0xB1, X7, X2; \
	VPMAXUD X2, X7, X7; \
	VMOVD  X7, 16(DI)

#define INITSTATS \
	VPXOR  Y4, Y4, Y4; \
	VPXOR  Y5, Y5, Y5; \
	VPCMPEQD Y6, Y6, Y6; \
	VPXOR  Y7, Y7, Y7; \
	VPXOR  Y8, Y8, Y8; \
	VPCMPEQD Y9, Y9, Y9; \
	VPSRLQ $32, Y9, Y9

// func cumsum8(dst, src *int32, n int, run int32) int32
TEXT ·cumsum8(SB), NOSPLIT, $0-36
	MOVQ dst+0(FP), DI
	MOVQ src+8(FP), SI
	MOVQ n+16(FP), CX
	MOVL run+24(FP), AX
	VMOVD AX, X0
	VPBROADCASTD X0, Y0
	VMOVDQU ones<>(SB), Y10
	SHRQ $3, CX
	JEQ  done
loop:
	VMOVDQU (SI), Y1
	PREFIX8
	VPADDD Y0, Y1, Y1
	VMOVDQU Y1, (DI)
	VPERMD Y1, Y10, Y0
	ADDQ $32, SI
	ADDQ $32, DI
	DECQ CX
	JNE  loop
done:
	VMOVD X0, AX
	MOVL AX, ret+32(FP)
	VZEROUPPER
	RET

// func diffstat8(src *int32, n int, run int32, st *depthStat) int32
TEXT ·diffstat8(SB), NOSPLIT, $0-36
	MOVQ src+0(FP), SI
	MOVQ n+8(FP), CX
	MOVL run+16(FP), AX
	VMOVD AX, X0
	VPBROADCASTD X0, Y0
	MOVQ st+24(FP), DI
	VMOVDQU ones<>(SB), Y10
	INITSTATS
	SHRQ $3, CX
	JEQ  done
loop:
	VMOVDQU (SI), Y1
	PREFIX8
	VPERMD Y1, Y10, Y11
	VPADDD Y0, Y1, Y1
	VPADDD Y11, Y0, Y0
	STATS8
	ADDQ $32, SI
	DECQ CX
	JNE  loop
done:
	STORESTATS
	VMOVD X0, AX
	MOVL AX, ret+32(FP)
	VZEROUPPER
	RET

// func depstat8(d *int32, n int, st *depthStat)
TEXT ·depstat8(SB), NOSPLIT, $0-24
	MOVQ d+0(FP), SI
	MOVQ n+8(FP), CX
	MOVQ st+16(FP), DI
	INITSTATS
	SHRQ $3, CX
	JEQ  done
loop:
	VMOVDQU (SI), Y1
	STATS8
	ADDQ $32, SI
	DECQ CX
	JNE  loop
done:
	STORESTATS
	VZEROUPPER
	RET

// func sub8(dst, a, b *int32, n int)
TEXT ·sub8(SB), NOSPLIT, $0-32
	MOVQ dst+0(FP), DI
	MOVQ a+8(FP), SI
	MOVQ b+16(FP), DX
	MOVQ n+24(FP), CX
	SHRQ $3, CX
	JEQ  done
loop:
	VMOVDQU (SI), Y1
	VPSUBD (DX), Y1, Y1
	VMOVDQU Y1, (DI)
	ADDQ $32, SI
	ADDQ $32, DX
	ADDQ $32, DI
	DECQ CX
	JNE  loop
done:
	VZEROUPPER
	RET

// func cross8(a, b *int32, n int, t int32) (lost, gained uint32)
TEXT ·cross8(SB), NOSPLIT, $0-40
	MOVQ a+0(FP), SI
	MOVQ b+8(FP), DX
	MOVQ n+16(FP), CX
	MOVL t+24(FP), AX
	DECL AX
	VMOVD AX, X0
	VPBROADCASTD X0, Y0
	VPXOR Y4, Y4, Y4
	VPXOR Y5, Y5, Y5
	SHRQ $3, CX
	JEQ  done
loop:
	VMOVDQU (SI), Y1
	VMOVDQU (DX), Y2
	VPCMPGTD Y0, Y1, Y1       // a >= t
	VPCMPGTD Y0, Y2, Y2       // b >= t
	VPANDN Y1, Y2, Y3         // a and not b
	VPSUBD Y3, Y4, Y4
	VPANDN Y2, Y1, Y3
	VPSUBD Y3, Y5, Y5
	ADDQ $32, SI
	ADDQ $32, DX
	DECQ CX
	JNE  loop
done:
	VPHADDD Y5, Y4, Y4        // a0+a1 a2+a3 b0+b1 b2+b3 | ...
	VPHADDD Y4, Y4, Y4        // a b a b | a b a b
	VEXTRACTI128 $1, Y4, X5
	VPADDD X5, X4, X4
	VMOVD X4, AX
	MOVL AX, lost+32(FP)
	VPEXTRD $1, X4, AX
	MOVL AX, gained+36(FP)
	VZEROUPPER
	RET

// func change64(p *int32) uint64
TEXT ·change64(SB), NOSPLIT, $0-16
	MOVQ p+0(FP), SI
	XORL AX, AX
	MOVL $8, CX
	ADDQ $224, SI
loop:
	VMOVDQU (SI), Y1
	VPCMPEQD -4(SI), Y1, Y1
	VMOVMSKPS Y1, DX
	SHLQ $8, AX
	ORQ  DX, AX
	SUBQ $32, SI
	DECL CX
	JNE  loop
	NOTQ AX
	MOVQ AX, ret+8(FP)
	VZEROUPPER
	RET

// func add8(dst, a *int32, n int)
TEXT ·add8(SB), NOSPLIT, $0-24
	MOVQ dst+0(FP), DI
	MOVQ a+8(FP), SI
	MOVQ n+16(FP), CX
	SHRQ $3, CX
	JEQ  done
loop:
	VMOVDQU (DI), Y1
	VPADDD (SI), Y1, Y1
	VMOVDQU Y1, (DI)
	ADDQ $32, SI
	ADDQ $32, DI
	DECQ CX
	JNE  loop
done:
	VZEROUPPER
	RET

// func qualbits32(w *uint64, q *byte, k int, lo, d uint32)
TEXT ·qualbits32(SB), NOSPLIT, $0-32
	MOVQ w+0(FP), DI
	MOVQ q+8(FP), SI
	MOVQ k+16(FP), CX
	MOVL lo+24(FP), AX
	VMOVD AX, X8
	VPBROADCASTB X8, Y8
	MOVL d+28(FP), AX
	VMOVD AX, X9
	VPBROADCASTB X9, Y9
	TESTQ CX, CX
	JEQ  done
loop:
	VMOVDQU (SI), Y0
	VPSUBB Y8, Y0, Y0
	VPMINUB Y9, Y0, Y1
	VPCMPEQB Y0, Y1, Y0
	VPMOVMSKB Y0, AX
	MOVL AX, (DI)
	ADDQ $32, SI
	ADDQ $4, DI
	DECQ CX
	JNE  loop
done:
	VZEROUPPER
	RET

DATA bit0<>+0(SB)/4, $0x01
DATA bit0<>+4(SB)/4, $0x02
DATA bit0<>+8(SB)/4, $0x04
DATA bit0<>+12(SB)/4, $0x08
DATA bit0<>+16(SB)/4, $0x10
DATA bit0<>+20(SB)/4, $0x20
DATA bit0<>+24(SB)/4, $0x40
DATA bit0<>+28(SB)/4, $0x80
GLOBL bit0<>(SB), RODATA|NOPTR, $32

// eight positions: bits B of Y0 to the counters at off(DI)
#define BITADD(B, off) \
	VPAND B, Y0, Y1; \
	VPCMPEQD B, Y1, Y1; \
	VMOVDQU off(DI), Y2; \
	VPSUBD Y1, Y2, Y2; \
	VMOVDQU Y2, off(DI)

// func bitadd32(cnt *int32, w *uint64, k int)
TEXT ·bitadd32(SB), NOSPLIT, $0-24
	MOVQ cnt+0(FP), DI
	MOVQ w+8(FP), SI
	MOVQ k+16(FP), CX
	VMOVDQU bit0<>(SB), Y8
	VPSLLD $8, Y8, Y9
	VPSLLD $16, Y8, Y10
	VPSLLD $24, Y8, Y11
	TESTQ CX, CX
	JEQ  done
loop:
	VPBROADCASTD (SI), Y0
	BITADD(Y8, 0)
	BITADD(Y9, 32)
	BITADD(Y10, 64)
	BITADD(Y11, 96)
	ADDQ $4, SI
	ADDQ $128, DI
	DECQ CX
	JNE  loop
done:
	VZEROUPPER
	RET

// func change8(d, c *int32, n int, sign int32)
TEXT ·change8(SB), NOSPLIT, $0-28
	MOVQ d+0(FP), DI
	MOVQ c+8(FP), SI
	MOVQ n+16(FP), CX
	MOVL sign+24(FP), AX
	VMOVD AX, X8
	VPBROADCASTD X8, Y8
	SHRQ $3, CX
	JEQ  done
loop:
	VMOVDQU (SI), Y0
	VPSUBD -4(SI), Y0, Y0
	VPSIGND Y8, Y0, Y0
	VPADDD (DI), Y0, Y0
	VMOVDQU Y0, (DI)
	ADDQ $32, SI
	ADDQ $32, DI
	DECQ CX
	JNE  loop
done:
	VZEROUPPER
	RET

DATA lanes<>+0(SB)/4, $0
DATA lanes<>+4(SB)/4, $4
DATA lanes<>+8(SB)/4, $1
DATA lanes<>+12(SB)/4, $5
DATA lanes<>+16(SB)/4, $2
DATA lanes<>+20(SB)/4, $6
DATA lanes<>+24(SB)/4, $3
DATA lanes<>+28(SB)/4, $7
GLOBL lanes<>(SB), RODATA|NOPTR, $32

// R = bits of the 32 depths at off(SI) that are more than Y0
#define REACH32(off, R) \
	VMOVDQU off(SI), Y1; \
	VMOVDQU off+32(SI), Y2; \
	VMOVDQU off+64(SI), Y3; \
	VMOVDQU off+96(SI), Y4; \
	VPCMPGTD Y0, Y1, Y1; \
	VPCMPGTD Y0, Y2, Y2; \
	VPCMPGTD Y0, Y3, Y3; \
	VPCMPGTD Y0, Y4, Y4; \
	VPACKSSDW Y2, Y1, Y1; \
	VPACKSSDW Y4, Y3, Y3; \
	VPACKSSWB Y3, Y1, Y1; \
	VPERMD Y1, Y7, Y1; \
	VPMOVMSKB Y1, R

// func reach64(w *uint64, d *int32, k int, t int32)
TEXT ·reach64(SB), NOSPLIT, $0-28
	MOVQ w+0(FP), DI
	MOVQ d+8(FP), SI
	MOVQ k+16(FP), CX
	MOVL t+24(FP), AX
	DECL AX
	VMOVD AX, X0
	VPBROADCASTD X0, Y0
	VMOVDQU lanes<>(SB), Y7
	TESTQ CX, CX
	JEQ  done
loop:
	REACH32(0, AX)
	REACH32(128, DX)
	MOVL AX, (DI)
	MOVL DX, 4(DI)
	ADDQ $256, SI
	ADDQ $8, DI
	DECQ CX
	JNE  loop
done:
	VZEROUPPER
	RET
