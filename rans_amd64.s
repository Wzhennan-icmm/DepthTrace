#include "textflag.h"

// The loops of rans.go for AVX2, BMI2 and LZCNT.

// ransWork
#define w_in   0
#define w_out  8
#define w_tab  16
#define w_n    24
#define w_part 32
#define w_bits 40
#define w_x    48
#define w_c    176

DATA rmask<>+0(SB)/4, $4095
GLOBL rmask<>(SB), RODATA|NOPTR, $4
DATA rlow<>+0(SB)/4, $32768
GLOBL rlow<>(SB), RODATA|NOPTR, $4
DATA rbyte<>+0(SB)/4, $255
GLOBL rbyte<>(SB), RODATA|NOPTR, $4
DATA rorder<>+0(SB)/8, $0x0000000400000000
DATA rorder<>+8(SB)/8, $0x0000000500000001
DATA rorder<>+16(SB)/8, $0x0000000600000002
DATA rorder<>+24(SB)/8, $0x0000000700000003
GLOBL rorder<>(SB), RODATA|NOPTR, $32

// ------------------------------------------------ 32 states, order 0 and 1

// Eight states X with their table entries E: the next states. SHIFT is the
// count of the first shift (an X register, or $12). Y4 = mask of the low
// bits, Y5 = 32768; clobbers Y11 - Y14, AX, BX. The words go to the lanes
// that need one through the permutations at R9.
#define NEXT32(X, E, SHIFT) \
	VPSRLD SHIFT, X, X; \
	VPSRLD $20, E, Y11; \
	VPMULLD Y11, X, Y11; \
	VPSRLD $8, E, Y12; \
	VPAND  Y4, Y12, Y12; \
	VPADDD Y11, X, X; \
	VPADDD Y12, X, X; \
	VPCMPGTD X, Y5, Y13; \
	VMOVMSKPS Y13, AX; \
	POPCNTL AX, BX; \
	VPMOVZXWD (SI), Y14; \
	VPMOVZXBD (R9)(AX*8), Y11; \
	VPERMD Y14, Y11, Y14; \
	VPSLLD $16, X, Y12; \
	VPOR   Y12, Y14, Y14; \
	VPBLENDVB Y13, Y14, X, X; \
	LEAQ   (SI)(BX*2), SI

#define LOOK0(X, E) \
	VPAND  Y4, X, Y8; \
	VPCMPEQD Y9, Y9, Y9; \
	VPGATHERDD Y9, (R8)(Y8*4), E

// The table of the symbol before, at C, is part of the index.
#define LOOK1(X, C, E) \
	VPAND  Y4, X, Y8; \
	VPOR   C, Y8, Y8; \
	VPCMPEQD Y9, Y9, Y9; \
	VPGATHERDD Y9, (R8)(Y8*4), E

// The same without the gather instruction, which is slow on AMD processors
// and on those of Intel that need the microcode against "Downfall": EL is the
// lower half of E, idx and EL are written first.
#define PICK8(E, EL) \
	VMOVDQU Y8, idx-32(SP); \
	MOVL  idx-32(SP), AX; \
	MOVL  idx-28(SP), BX; \
	VMOVD (R8)(AX*4), EL; \
	VPINSRD $1, (R8)(BX*4), EL, EL; \
	MOVL  idx-24(SP), AX; \
	MOVL  idx-20(SP), BX; \
	VPINSRD $2, (R8)(AX*4), EL, EL; \
	VPINSRD $3, (R8)(BX*4), EL, EL; \
	MOVL  idx-16(SP), AX; \
	MOVL  idx-12(SP), BX; \
	VMOVD (R8)(AX*4), X9; \
	VPINSRD $1, (R8)(BX*4), X9, X9; \
	MOVL  idx-8(SP), AX; \
	MOVL  idx-4(SP), BX; \
	VPINSRD $2, (R8)(AX*4), X9, X9; \
	VPINSRD $3, (R8)(BX*4), X9, X9; \
	VINSERTI128 $1, X9, E, E

#define LOOK0S(X, E, EL) \
	VPAND  Y4, X, Y8; \
	PICK8(E, EL)

#define LOOK1S(X, C, E, EL) \
	VPAND  Y4, X, Y8; \
	VPOR   C, Y8, Y8; \
	PICK8(E, EL)

// 32 symbols from A, B (packed words) to (DX)
#define STORE32(A, B) \
	VPACKUSWB B, A, A; \
	VMOVDQU rorder<>(SB), Y8; \
	VPERMD A, Y8, A; \
	VMOVDQU A, (DX); \
	ADDQ $32, DX

#define LOAD32 \
	MOVQ w+0(FP), DI; \
	MOVQ perm+8(FP), R9; \
	MOVQ w_in(DI), SI; \
	MOVQ w_tab(DI), R8; \
	MOVQ w_n(DI), CX; \
	VMOVDQU (w_x+0)(DI), Y0; \
	VMOVDQU (w_x+32)(DI), Y1; \
	VMOVDQU (w_x+64)(DI), Y2; \
	VMOVDQU (w_x+96)(DI), Y3; \
	VPBROADCASTD rlow<>(SB), Y5; \
	VPBROADCASTD rbyte<>(SB), Y15

#define SAVE32 \
	VMOVDQU Y0, (w_x+0)(DI); \
	VMOVDQU Y1, (w_x+32)(DI); \
	VMOVDQU Y2, (w_x+64)(DI); \
	VMOVDQU Y3, (w_x+96)(DI); \
	MOVQ SI, w_in(DI); \
	VZEROUPPER

#define LOAD4 \
	MOVQ w+0(FP), CX; \
	MOVQ w_in(CX), SI; \
	MOVQ w_out(CX), DX; \
	MOVQ w_tab(CX), DI; \
	MOVL (w_x+0)(CX), R8; \
	MOVL (w_x+4)(CX), R9; \
	MOVL (w_x+8)(CX), R10; \
	MOVL (w_x+12)(CX), R11

#define SAVE4 \
	MOVQ w+0(FP), CX; \
	MOVL R8, (w_x+0)(CX); \
	MOVL R9, (w_x+4)(CX); \
	MOVL R10, (w_x+8)(CX); \
	MOVL R11, (w_x+12)(CX); \
	MOVQ SI, w_in(CX); \
	MOVQ DX, w_out(CX)

// func rans32o0x(w *ransWork, perm *[256][8]uint8)
TEXT ·rans32o0x(SB), NOSPLIT, $0-16
	LOAD32
	MOVQ w_out(DI), DX
	VPBROADCASTD rmask<>(SB), Y4
	TESTQ CX, CX
	JLE  done0
loop0:
	LOOK0(Y0, Y6)
	NEXT32(Y0, Y6, $12)
	LOOK0(Y1, Y7)
	NEXT32(Y1, Y7, $12)
	VPAND Y15, Y6, Y6
	VPAND Y15, Y7, Y7
	VPACKUSDW Y7, Y6, Y6
	LOOK0(Y2, Y7)
	NEXT32(Y2, Y7, $12)
	LOOK0(Y3, Y10)
	NEXT32(Y3, Y10, $12)
	VPAND Y15, Y7, Y7
	VPAND Y15, Y10, Y10
	VPACKUSDW Y10, Y7, Y7
	STORE32(Y6, Y7)
	DECQ CX
	JNE  loop0
done0:
	SAVE32
	MOVQ DX, w_out(DI)
	RET

// rans32o1x writes the 32 symbols of a step next to each other to rows.
//
// func rans32o1x(w *ransWork, perm *[256][8]uint8, rows *byte)
TEXT ·rans32o1x(SB), NOSPLIT, $0-24
	LOAD32
	MOVQ rows+16(FP), DX
	MOVQ w_bits(DI), AX
	MOVL $1, BX
	SHLXL AX, BX, BX
	DECL BX
	VMOVD BX, X4
	VPBROADCASTD X4, Y4
	VMOVD AX, X10       // the shift; Y10 has no other use here
	TESTQ CX, CX
	JLE  done1
loop1:
	LOOK1(Y0, (w_c+0)(DI), Y6)
	NEXT32(Y0, Y6, X10)
	VPAND Y15, Y6, Y6
	VPSLLD $12, Y6, Y8
	VMOVDQU Y8, (w_c+0)(DI)
	LOOK1(Y1, (w_c+32)(DI), Y7)
	NEXT32(Y1, Y7, X10)
	VPAND Y15, Y7, Y7
	VPSLLD $12, Y7, Y8
	VMOVDQU Y8, (w_c+32)(DI)
	VPACKUSDW Y7, Y6, Y6
	LOOK1(Y2, (w_c+64)(DI), Y7)
	NEXT32(Y2, Y7, X10)
	VPAND Y15, Y7, Y7
	VPSLLD $12, Y7, Y8
	VMOVDQU Y8, (w_c+64)(DI)
	VMOVDQU Y7, (DX)        // for a moment: no register is free
	LOOK1(Y3, (w_c+96)(DI), Y7)
	NEXT32(Y3, Y7, X10)
	VPAND Y15, Y7, Y7
	VPSLLD $12, Y7, Y8
	VMOVDQU Y8, (w_c+96)(DI)
	VMOVDQU (DX), Y8
	VPACKUSDW Y7, Y8, Y7
	STORE32(Y6, Y7)
	DECQ CX
	JNE  loop1
done1:
	SAVE32
	RET

// func rans32o0s(w *ransWork, perm *[256][8]uint8)
TEXT ·rans32o0s(SB), NOSPLIT, $32-16
	LOAD32
	MOVQ w_out(DI), DX
	VPBROADCASTD rmask<>(SB), Y4
	TESTQ CX, CX
	JLE  done0s
loop0s:
	LOOK0S(Y0, Y6, X6)
	NEXT32(Y0, Y6, $12)
	LOOK0S(Y1, Y7, X7)
	NEXT32(Y1, Y7, $12)
	VPAND Y15, Y6, Y6
	VPAND Y15, Y7, Y7
	VPACKUSDW Y7, Y6, Y6
	LOOK0S(Y2, Y7, X7)
	NEXT32(Y2, Y7, $12)
	LOOK0S(Y3, Y10, X10)
	NEXT32(Y3, Y10, $12)
	VPAND Y15, Y7, Y7
	VPAND Y15, Y10, Y10
	VPACKUSDW Y10, Y7, Y7
	STORE32(Y6, Y7)
	DECQ CX
	JNE  loop0s
done0s:
	SAVE32
	MOVQ DX, w_out(DI)
	RET

// func rans32o1s(w *ransWork, perm *[256][8]uint8, rows *byte)
TEXT ·rans32o1s(SB), NOSPLIT, $32-24
	LOAD32
	MOVQ rows+16(FP), DX
	MOVQ w_bits(DI), AX
	MOVL $1, BX
	SHLXL AX, BX, BX
	DECL BX
	VMOVD BX, X4
	VPBROADCASTD X4, Y4
	VMOVD AX, X10       // the shift; Y10 has no other use here
	TESTQ CX, CX
	JLE  done1s
loop1s:
	LOOK1S(Y0, (w_c+0)(DI), Y6, X6)
	NEXT32(Y0, Y6, X10)
	VPAND Y15, Y6, Y6
	VPSLLD $12, Y6, Y8
	VMOVDQU Y8, (w_c+0)(DI)
	LOOK1S(Y1, (w_c+32)(DI), Y7, X7)
	NEXT32(Y1, Y7, X10)
	VPAND Y15, Y7, Y7
	VPSLLD $12, Y7, Y8
	VMOVDQU Y8, (w_c+32)(DI)
	VPACKUSDW Y7, Y6, Y6
	LOOK1S(Y2, (w_c+64)(DI), Y7, X7)
	NEXT32(Y2, Y7, X10)
	VPAND Y15, Y7, Y7
	VPSLLD $12, Y7, Y8
	VMOVDQU Y8, (w_c+64)(DI)
	VMOVDQU Y7, (DX)        // for a moment: no register is free
	LOOK1S(Y3, (w_c+96)(DI), Y7, X7)
	NEXT32(Y3, Y7, X10)
	VPAND Y15, Y7, Y7
	VPSLLD $12, Y7, Y8
	VMOVDQU Y8, (w_c+96)(DI)
	VMOVDQU (DX), Y8
	VPACKUSDW Y7, Y8, Y7
	STORE32(Y6, Y7)
	DECQ CX
	JNE  loop1s
done1s:
	SAVE32
	RET

// A round of a perfect shuffle of eight registers.
#define ROUND(A0, A1, A2, A3, A4, A5, A6, A7, B0, B1, B2, B3, B4, B5, B6, B7) \
	VPUNPCKLBW A4, A0, B0; \
	VPUNPCKHBW A4, A0, B1; \
	VPUNPCKLBW A5, A1, B2; \
	VPUNPCKHBW A5, A1, B3; \
	VPUNPCKLBW A6, A2, B4; \
	VPUNPCKHBW A6, A2, B5; \
	VPUNPCKLBW A7, A3, B6; \
	VPUNPCKHBW A7, A3, B7

#define ROWS(OP) \
	VMOVDQU (SI), Y0; \
	VMOVDQU 32(SI), Y1; \
	VMOVDQU 64(SI), Y2; \
	VMOVDQU 96(SI), Y3; \
	VMOVDQU 128(SI), Y4; \
	VMOVDQU 160(SI), Y5; \
	VMOVDQU 192(SI), Y6; \
	VMOVDQU 224(SI), Y7; \
	OP 256(SI), Y0, Y0; \
	OP 288(SI), Y1, Y1; \
	OP 320(SI), Y2, Y2; \
	OP 352(SI), Y3, Y3; \
	OP 384(SI), Y4, Y4; \
	OP 416(SI), Y5, Y5; \
	OP 448(SI), Y6, Y6; \
	OP 480(SI), Y7, Y7; \
	ROUND(Y0, Y1, Y2, Y3, Y4, Y5, Y6, Y7, Y8, Y9, Y10, Y11, Y12, Y13, Y14, Y15); \
	ROUND(Y8, Y9, Y10, Y11, Y12, Y13, Y14, Y15, Y0, Y1, Y2, Y3, Y4, Y5, Y6, Y7); \
	ROUND(Y0, Y1, Y2, Y3, Y4, Y5, Y6, Y7, Y8, Y9, Y10, Y11, Y12, Y13, Y14, Y15)

// Column k of the first half of the rows to DX, of the second to BX.
#define COLUMN(X, Y) \
	VMOVDQU X, (DX); \
	VEXTRACTI128 $1, Y, (BX); \
	ADDQ CX, DX; \
	ADDQ CX, BX

#define COLUMNS \
	COLUMN(X8, Y8) \
	COLUMN(X9, Y9) \
	COLUMN(X10, Y10) \
	COLUMN(X11, Y11) \
	COLUMN(X12, Y12) \
	COLUMN(X13, Y13) \
	COLUMN(X14, Y14) \
	COLUMN(X15, Y15)

// columns16 writes 16 rows of 32 bytes as 32 columns, part bytes apart.
//
// func columns16(dst uintptr, part int, rows *byte)
TEXT ·columns16(SB), NOSPLIT, $0-24
	MOVQ dst+0(FP), DX
	MOVQ part+8(FP), CX
	MOVQ rows+16(FP), SI
	MOVQ CX, BX
	SHLQ $4, BX
	ADDQ DX, BX
	ROWS(VPUNPCKLBW)
	COLUMNS
	ROWS(VPUNPCKHBW)
	COLUMNS
	VZEROUPPER
	RET

// ------------------------------------------------------------- four states
//
// With 4x8 the next eight bytes of the input, W (R14), are loaded once for a
// step of all four states, which take what they need from its end. T (R15)
// counts the bits taken, CX is what one state takes.

// The state X with the table entry in AX, shifted already: the next one, not
// renewed yet, in BX. Clobbers AX.
#define ADVANCE(X) \
	MOVL AX, BX; \
	SHRL $20, BX; \
	IMULL X, BX; \
	SHRL $8, AX; \
	ANDL $4095, AX; \
	ADDL X, AX; \
	ADDL AX, BX

// a word if the state is below 1 << 15
#define NEXT16(X) \
	ADVANCE(X); \
	MOVL BX, X; \
	SHLL $16, X; \
	MOVWLZX (SI), AX; \
	ORL  AX, X; \
	LEAQ 2(SI), AX; \
	CMPL BX, $32768; \
	CMOVQCS AX, SI; \
	CMOVLCC BX, X

// no, one or two bytes, so that the state is 1 << 23 or more: eight bits for
// each eight leading zeros after the first; W has the next byte at the top
#define NEXT8(X) \
	ADVANCE(X); \
	LZCNTL BX, CX; \
	DECL CX; \
	ANDL $24, CX; \
	ADDL CX, R15; \
	SHLXL CX, BX, X; \
	ROLQ CX, R14; \
	BZHIL CX, R14, AX; \
	ORL  AX, X

#define WINDOW16
#define TAKEN16

#define WINDOW8 \
	MOVQ (SI), R14; \
	BSWAPQ R14; \
	XORL R15, R15

#define TAKEN8 \
	SHRL $3, R15; \
	ADDQ R15, SI

#define LANE0(X, K, NEXT) \
	MOVL X, AX; \
	ANDL $4095, AX; \
	MOVL (DI)(AX*4), AX; \
	MOVB AX, K(DX); \
	SHRL $12, X; \
	NEXT(X)

// The table of the symbol before is chosen by C; BP = bits of a state that
// choose the entry.
#define LANE1(X, C, OUT, NEXT) \
	MOVL X, AX; \
	ANDL mask-24(SP), AX; \
	ORL  C, AX; \
	MOVL (DI)(AX*4), AX; \
	MOVBLZX AX, BX; \
	MOVB BX, OUT; \
	SHLL $12, BX; \
	MOVL BX, C; \
	SHRXL BP, X, X; \
	NEXT(X)

#define ORDER0(NEXT, WINDOW, TAKEN) \
	LOAD4; \
	MOVQ w_n(CX), R12; \
	TESTQ R12, R12; \
	JLE  done; \
loop: \
	WINDOW; \
	LANE0(R8, 0, NEXT); \
	LANE0(R9, 1, NEXT); \
	LANE0(R10, 2, NEXT); \
	LANE0(R11, 3, NEXT); \
	TAKEN; \
	ADDQ $4, DX; \
	DECQ R12; \
	JNE  loop; \
done: \
	SAVE4

#define ORDER1(NEXT, WINDOW, TAKEN) \
	LOAD4; \
	MOVQ w_bits(CX), BP; \
	MOVL $1, AX; \
	SHLXL BP, AX, AX; \
	DECL AX; \
	MOVL AX, mask-24(SP); \
	MOVQ w_part(CX), R12; \
	LEAQ (R12)(R12*2), R13; \
	MOVQ w_n(CX), AX; \
	MOVQ AX, n-32(SP); \
	MOVOU w_c(CX), X0; \
	MOVOU X0, c-16(SP); \
	TESTQ AX, AX; \
	JLE  done; \
loop: \
	WINDOW; \
	LANE1(R8, c-16(SP), (DX), NEXT); \
	LANE1(R9, c-12(SP), (DX)(R12*1), NEXT); \
	LANE1(R10, c-8(SP), (DX)(R12*2), NEXT); \
	LANE1(R11, c-4(SP), (DX)(R13*1), NEXT); \
	TAKEN; \
	INCQ DX; \
	DECQ n-32(SP); \
	JNE  loop; \
done: \
	SAVE4; \
	MOVOU c-16(SP), X0; \
	MOVOU X0, w_c(CX)

// func rans4o0(w *ransWork)
TEXT ·rans4o0(SB), NOSPLIT, $0-8
	ORDER0(NEXT16, WINDOW16, TAKEN16)
	RET

// func rans4o1(w *ransWork)
TEXT ·rans4o1(SB), NOSPLIT, $32-8
	ORDER1(NEXT16, WINDOW16, TAKEN16)
	RET

// func rans8o0(w *ransWork)
TEXT ·rans8o0(SB), NOSPLIT, $0-8
	ORDER0(NEXT8, WINDOW8, TAKEN8)
	RET

// Two streams at a time. The states of one stream wait for each other's
// input and for the multiplication, which leaves half of the processor idle.
// The states stay in memory between the steps.

#define ENTER(W) \
	MOVQ w_in(W), SI; \
	MOVQ w_out(W), DX; \
	MOVQ w_tab(W), DI; \
	MOVL (w_x+0)(W), R8; \
	MOVL (w_x+4)(W), R9; \
	MOVL (w_x+8)(W), R10; \
	MOVL (w_x+12)(W), R11; \
	WINDOW8

#define LEAVE(W) \
	TAKEN8; \
	MOVQ SI, w_in(W); \
	MOVL R8, (w_x+0)(W); \
	MOVL R9, (w_x+4)(W); \
	MOVL R10, (w_x+8)(W); \
	MOVL R11, (w_x+12)(W); \
	MOVQ DX, w_out(W)

#define STEP0(W) \
	ENTER(W); \
	LANE0(R8, 0, NEXT8); \
	LANE0(R9, 1, NEXT8); \
	LANE0(R10, 2, NEXT8); \
	LANE0(R11, 3, NEXT8); \
	ADDQ $4, DX; \
	LEAVE(W)

// Order 1 of 4x8, see tables8: C = the table of the symbol before, from DI.
// The next state, not renewed yet, ends up in X.
#define LANE8(X, C, OUT) \
	MOVL X, AX; \
	ANDL $4095, AX; \
	MOVL C, CX; \
	ADDQ DI, CX; \
	MOVBLZX (CX)(AX*1), BX; \
	MOVB BX, OUT; \
	MOVL 4096(CX)(BX*4), CX; \
	SHLL $13, BX; \
	MOVL BX, C; \
	SHRL $12, X; \
	MOVWLZX CX, BX; \
	SHRL $16, CX; \
	IMULL CX, X; \
	SUBL BX, AX; \
	ADDL AX, X; \
	LZCNTL X, CX; \
	DECL CX; \
	ANDL $24, CX; \
	ADDL CX, R15; \
	SHLXL CX, X, X; \
	ROLQ CX, R14; \
	BZHIL CX, R14, AX; \
	ORL  AX, X

#define STEP1(W) \
	ENTER(W); \
	MOVQ w_part(W), R12; \
	LANE8(R8, (w_c+0)(W), (DX)); \
	LANE8(R9, (w_c+4)(W), (DX)(R12*1)); \
	LANE8(R10, (w_c+8)(W), (DX)(R12*2)); \
	LEAQ (R12)(R12*2), R12; \
	LANE8(R11, (w_c+12)(W), (DX)(R12*1)); \
	INCQ DX; \
	LEAVE(W)

// func rans8o1(w *ransWork)
TEXT ·rans8o1(SB), NOSPLIT, $8-8
	MOVQ w+0(FP), CX
	MOVQ CX, BP
	MOVQ w_n(BP), R13
	MOVQ w_in(BP), SI
	MOVQ w_out(BP), DX
	MOVQ w_tab(BP), DI
	MOVL (w_x+0)(BP), R8
	MOVL (w_x+4)(BP), R9
	MOVL (w_x+8)(BP), R10
	MOVL (w_x+12)(BP), R11
	TESTQ R13, R13
	JLE  done
loop:
	WINDOW8
	MOVQ w_part(BP), R12
	LANE8(R8, (w_c+0)(BP), (DX))
	LANE8(R9, (w_c+4)(BP), (DX)(R12*1))
	LANE8(R10, (w_c+8)(BP), (DX)(R12*2))
	LEAQ (R12)(R12*2), R12
	LANE8(R11, (w_c+12)(BP), (DX)(R12*1))
	TAKEN8
	INCQ DX
	DECQ R13
	JNE  loop
done:
	MOVQ SI, w_in(BP)
	MOVQ DX, w_out(BP)
	MOVL R8, (w_x+0)(BP)
	MOVL R9, (w_x+4)(BP)
	MOVL R10, (w_x+8)(BP)
	MOVL R11, (w_x+12)(BP)
	RET

// func rans8o0p(a, b *ransWork)
TEXT ·rans8o0p(SB), NOSPLIT, $8-16
	MOVQ a+0(FP), R13
	MOVQ b+8(FP), BP
	MOVQ w_n(R13), R12
	TESTQ R12, R12
	JLE  done
loop:
	STEP0(R13)
	STEP0(BP)
	DECQ R12
	JNE  loop
done:
	RET

// func rans8o1p(a, b *ransWork)
TEXT ·rans8o1p(SB), NOSPLIT, $8-16
	MOVQ a+0(FP), R13
	MOVQ b+8(FP), BP
	MOVQ w_n(R13), AX
	MOVQ AX, n-8(SP)
	TESTQ AX, AX
	JLE  done
loop:
	STEP1(R13)
	STEP1(BP)
	DECQ n-8(SP)
	JNE  loop
done:
	RET

DATA rsteps<>+0(SB)/8, $0x0000010000000000
DATA rsteps<>+8(SB)/8, $0x0000030000000200
DATA rsteps<>+16(SB)/8, $0x0000050000000400
DATA rsteps<>+24(SB)/8, $0x0000070000000600
GLOBL rsteps<>(SB), RODATA|NOPTR, $32
DATA rstep16<>+0(SB)/4, $0x1000
GLOBL rstep16<>(SB), RODATA|NOPTR, $4

// fillsym16 writes e, e + 256, e + 512 ... to n entries, a multiple of 16.
//
// func fillsym16(tab *uint32, n int, e uint32)
TEXT ·fillsym16(SB), NOSPLIT, $0-20
	MOVQ tab+0(FP), DI
	MOVQ n+8(FP), CX
	MOVL e+16(FP), AX
	VMOVD AX, X0
	VPBROADCASTD X0, Y0
	VPADDD rsteps<>(SB), Y0, Y0
	VPBROADCASTD rstep16<>(SB), Y2
	VPSRLD $1, Y2, Y1
	VPADDD Y1, Y0, Y1
	SHRQ $4, CX
	JE   done
loop:
	VMOVDQU Y0, (DI)
	VMOVDQU Y1, 32(DI)
	VPADDD Y2, Y0, Y0
	VPADDD Y2, Y1, Y1
	ADDQ $64, DI
	DECQ CX
	JNE  loop
done:
	VZEROUPPER
	RET
