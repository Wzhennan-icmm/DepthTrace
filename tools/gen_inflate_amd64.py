#!/usr/bin/env python3
"""Generates inflate_amd64.s:  python3 tools/gen_inflate_amd64.py > inflate_amd64.s

The loops decode 1-4 DEFLATE streams ("lanes") at once, see inflate.go for
the idea and the format of the table entries. One turn of fastN advances each
lane by one step:

    look up a literal entry (one or two literals)
    look up a literal entry
    look up a literal entry or a match, copy the match

The first two lookups are interleaved over the lanes instruction block by
instruction block, so that the dependent chain of one lane fills the time the
others wait for their table entries. A lookup that finds a match advances
nothing, the next one finds it again; a literal in the third place is
followed by a copy of length 0. The only branches are those for the rare
cases: symbols that need a second table or a long copy, overlapping copies,
the end of a DEFLATE block and the end of the output.

litsN is the same with five literal lookups and no match, for data with few
matches; a match takes the path for special symbols.

Per lane, three registers hold O (output position), W (window: the next input
bits) and S (bits used since the window was loaded; only the low six bits
count, table entries are added whole). The input position is in memory.

wideN and wlitsN are a second version for up to five lanes. S is not kept
there: the top bit of the window is set when it is loaded, so that the number
of zeros above it tells how many bits have been used. That takes fewer
instructions but more time for a single lane. Which one is quicker depends on
the processor, see loopTuner in inflate.go.
"""
LOOKS, LITLOOKS = 3, 5
REG3 = [('SI', 'R8', 'R9'), ('DI', 'R10', 'R11'), ('BP', 'R12', 'R14'), ('R15', 'AX', 'DX')]
REG2 = [('SI', 'R8', 'DX'), ('DI', 'R9', 'DX'), ('BP', 'R10', 'DX'), ('R15', 'R11', 'DX'), ('AX', 'R12', 'DX')]  # DX: scratch
REG, WIDE = REG3, False
out = []

def w(s): out.append('\t' + s)
def label(s): out.append(s + ':')
def comment(s): out.append('\t// ' + s)

def mem(k, field, idx=None):
    return f'({k}*lane__size+{field})(R13)' + (f'({idx}*4)' if idx else '')

def refill(P, W):
    """W = the next 57 or more bits at position P; destroys P."""
    w(f'MOVL    {P}, {W}'); w(f'SHRQ    $3, {P}'); w(f'ANDL    $7, {W}'); w(f'SHRXQ   {W}, ({P}), {W}')
    if WIDE: w(f'ORQ     R14, {W}')

def used(k, S):
    """S = the input position after the bits used of the window."""
    if WIDE: w(f'LZCNTQ  {REG[k][1]}, {S}')
    else: w(f'ANDL    $63, {S}')

def look(k, first):
    """Literal lookup: write two bytes, advance by the number of literals."""
    O, W, S = REG[k]
    w(f'MOVL    {W}, BX'); w('ANDL    $const_litMask, BX')
    if WIDE:
        w(f'MOVL    {mem(k, "lane_lit", "BX")}, CX'); w(f'MOVBLZX {mem(k, "lane_lit+1", "BX")}, BX')
        w(f'SHRXQ   CX, {W}, {W}'); w('SHRL    $16, CX')
    elif first:
        w(f'MOVL    {mem(k, "lane_lit", "BX")}, {S}'); w(f'MOVBLZX {mem(k, "lane_lit+1", "BX")}, BX')
        w(f'RORXL   $16, {S}, CX'); w(f'SHRXQ   {S}, {W}, {W}')
    else:
        w(f'MOVL    {mem(k, "lane_lit", "BX")}, CX'); w(f'MOVBLZX {mem(k, "lane_lit+1", "BX")}, BX')
        w(f'SHRXQ   CX, {W}, {W}'); w(f'ADDL    CX, {S}'); w('RORXL   $16, CX, CX')
    w(f'MOVW    CX, ({O})'); w(f'ADDQ    BX, {O}')

def commit(k):
    """Advance the input position by the bits used and reload the window."""
    O, W, S = REG[k]
    used(k, S); w(f'ADDQ    {mem(k, "lane_p")}, {S}'); w(f'MOVQ    {S}, {mem(k, "lane_p")}')
    refill(S, W)

def last_look(k, lits):
    O, W, S = REG[k]
    w(f'MOVL    {W}, BX'); w('ANDL    $const_litMask, BX')
    w(f'MOVL    {mem(k, "lane_lit", "BX")}, CX'); w(f'MOVBLZX {mem(k, "lane_lit+1", "BX")}, BX')
    w(f'SHRXQ   CX, {W}, {W}')
    if not WIDE: w(f'ADDL    CX, {S}')
    if lits:
        w('TESTB   $0x80, CX'); w(f'JNE     special{k}')
        w('RORXL   $16, CX, CX'); w(f'MOVW    CX, ({O})'); w(f'ADDQ    BX, {O}')
        commit(k)
        return
    w('CMPB    CX, $-64'); w(f'JEQ     special{k}')
    comment('flags: LT = match, GT = literals')
    w('RORXL   $16, CX, CX'); w(f'MOVW    CX, ({O})'); w(f'LEAQ    ({O})(BX*1), {O}')
    w('CMOVLGT zero<>(SB), CX'); w('RORXL   $8, CX, BX'); w(f'SHRXQ   BX, {W}, {W}')
    if not WIDE: w(f'LEAL    ({S})(BX*1), {S}')
    w('MOVBLZX CX, CX'); w(f'MOVBLZX {W}, BX'); w('CMOVLGT null<>(SB), BX')
    w(f'MOVLQSX {mem(k, "lane_dist", "BX")}, BX')
    if WIDE:
        X = S
        w(f'BZHIQ   BX, {W}, {X}'); w(f'SHRXQ   BX, {W}, {W}')
    else:
        X = W
        w(f'ADDL    BX, {S}'); w(f'BZHIQ   BX, {W}, {X}')
    w('SARQ    $8, BX'); w(f'SHRXQ   BX, {X}, {X}'); w('SARQ    $8, BX'); w(f'SUBQ    {X}, BX')
    commit(k)
    comment('BX = - distance, CX = length')
    w(f'LEAQ    (BX)(CX*1), {S}'); w(f'TESTQ   {S}, {S}'); w(f'JGT     near{k}')
    w(f'VMOVDQU ({O})(BX*1), Y0'); w(f'VMOVDQU 32({O})(BX*1), Y1'); w(f'VMOVDQU Y0, ({O})'); w(f'VMOVDQU Y1, 32({O})')
    w(f'ADDQ    CX, {O}')

def slow(k, n):
    """The rare cases of lane k. S holds the input position here; two
    registers of another lane are saved for scratch."""
    O, W, S = REG[k]
    other = REG[3 if k != 3 else 0]
    X, Y = other[:2] if WIDE else other[1:]
    nxt = f'last{k+1}' if k + 1 < n else 'turn'
    save = lambda: (w(f'MOVQ    {X}, x-16(SP)'), w(f'MOVQ    {Y}, y-8(SP)'))
    restore = lambda: (w(f'MOVQ    x-16(SP), {X}'), w(f'MOVQ    y-8(SP), {Y}'))
    out.append('')
    comment(f'lane {k}: a special symbol (or a match, in litsN); CX = entry')
    label(f'special{k}')
    save()
    used(k, S); w(f'ADDQ    {mem(k, "lane_p")}, {S}')
    w(f'MOVQ    {S}, BX'); w('SHRQ    $3, BX'); w(f'MOVL    {S}, {X}'); w(f'ANDL    $7, {X}'); w(f'SHRXQ   {X}, (BX), {W}')
    w(f'MOVL    CX, {Y}'); w('SHRL    $16, CX')
    w(f'TESTB   $0x40, {Y}'); w(f'JEQ     match{k}')
    w('TESTL   $0x8000, CX'); w(f'JNE     sub{k}'); w('CMPL    CX, $0x4000'); w(f'JCS     leave{k}'); w(f'JMP     long{k}')
    label(f'sub{k}')
    comment('second-level table')
    w(f'MOVL    CX, {X}'); w(f'SHRL    $12, {X}'); w(f'ANDL    $7, {X}'); w(f'ADDL    $1, {X}')
    w(f'SHRQ    $const_litBits, {W}'); w(f'BZHIQ   {X}, {W}, BX'); w('ANDL    $0xfff, CX'); w('ADDL    CX, BX')
    w(f'MOVL    {mem(k, "lane_lit", "BX")}, {Y}'); w(f'MOVWLZX {mem(k, "lane_lit+2", "BX")}, CX'); w(f'ADDQ    $const_litBits, {S}')
    w(f'TESTB   $0x40, {Y}'); w(f'JNE     subx{k}'); w(f'TESTB   $0x80, {Y}'); w(f'JNE     match{k}')
    w(f'MOVB    CX, ({O})'); w(f'ADDQ    $1, {O}'); w(f'ANDL    $63, {Y}'); w(f'ADDQ    {Y}, {S}'); w(f'JMP     done{k}')
    label(f'subx{k}')
    w('CMPL    CX, $0x4000'); w(f'JCC     long{k}'); w(f'SUBQ    $const_litBits, {S}'); w(f'JMP     leave{k}')
    label(f'match{k}')
    comment('CX = length, bits << 8')
    w('MOVL    CX, BX'); w('SHRL    $8, BX'); w('MOVBLZX CX, CX'); w(f'SHRXQ   BX, {W}, {W}'); w(f'ADDQ    BX, {S}'); w(f'JMP     dist{k}')
    label(f'long{k}')
    comment('length symbol << 4 | code bits')
    w('MOVL    CX, BX'); w('ANDL    $15, BX'); w(f'SHRXQ   BX, {W}, {W}'); w(f'ADDQ    BX, {S}')
    w('SHRL    $4, CX'); w('ANDL    $31, CX'); w(f'LEAQ    lengths<>(SB), {X}'); w(f'MOVL    ({X})(CX*4), {X}')
    w(f'MOVWLZX {X}, CX'); w(f'SHRL    $16, {X}'); w(f'BZHIQ   {X}, {W}, BX'); w('ADDL    BX, CX'); w(f'SHRXQ   {X}, {W}, {W}'); w(f'ADDQ    {X}, {S}')
    label(f'dist{k}')
    w(f'MOVBLZX {W}, BX'); w(f'MOVLQSX {mem(k, "lane_dist", "BX")}, BX'); w('TESTQ   BX, BX'); w(f'JLT     found{k}')
    w('CMPL    BX, $0x7fff0000'); w(f'JEQ     bad{k}')
    w(f'SHRQ    $const_distBits, {W}'); w(f'ADDQ    $const_distBits, {S}'); w(f'MOVL    BX, {X}'); w(f'SHRL    $8, {X}'); w(f'BZHIQ   {X}, {W}, {X}')
    w('SHRL    $16, BX'); w(f'ADDL    {X}, BX'); w(f'MOVLQSX {mem(k, "lane_dist", "BX")}, BX'); w('TESTQ   BX, BX'); w(f'JGE     bad{k}')
    label(f'found{k}')
    w(f'MOVBLZX BX, {X}'); w(f'ADDQ    {X}, {S}'); w(f'BZHIQ   BX, {W}, {W}'); w('SARQ    $8, BX'); w(f'SHRXQ   BX, {W}, {W}'); w('SARQ    $8, BX'); w(f'SUBQ    {W}, BX')
    label(f'copy{k}')
    comment('BX = - distance, CX = length')
    w(f'LEAQ    32({O})(CX*1), {X}'); w(f'CMPQ    {X}, {mem(k, "lane_oend")}'); w(f'JHI     exact{k}')
    w(f'ADDQ    {O}, CX'); w('CMPQ    BX, $-32'); w(f'JGT     lt32{k}')
    label(f'by32{k}')
    w(f'VMOVDQU ({O})(BX*1), Y0'); w(f'VMOVDQU Y0, ({O})'); w(f'ADDQ    $32, {O}'); w(f'CMPQ    {O}, CX'); w(f'JCS     by32{k}'); w(f'MOVQ    CX, {O}'); w(f'JMP     done{k}')
    label(f'lt32{k}')
    w('CMPQ    BX, $-16'); w(f'JGT     lt16{k}')
    label(f'by16{k}')
    w(f'VMOVDQU ({O})(BX*1), X0'); w(f'VMOVDQU X0, ({O})'); w(f'ADDQ    $16, {O}'); w(f'CMPQ    {O}, CX'); w(f'JCS     by16{k}'); w(f'MOVQ    CX, {O}'); w(f'JMP     done{k}')
    label(f'lt16{k}')
    comment('repeat a pattern of 1-15 bytes')
    w(f'VMOVDQU ({O})(BX*1), X0'); w('NEGQ    BX'); w('SHLQ    $4, BX'); w(f'LEAQ    pattern<>(SB), {X}'); w(f'VPSHUFB ({X})(BX*1), X0, X0'); w('SHRQ    $4, BX')
    w(f'LEAQ    period<>(SB), {X}'); w(f'MOVBLZX ({X})(BX*1), BX')
    label(f'rep{k}')
    w(f'VMOVDQU X0, ({O})'); w(f'ADDQ    BX, {O}'); w(f'CMPQ    {O}, CX'); w(f'JCS     rep{k}'); w(f'MOVQ    CX, {O}'); w(f'JMP     done{k}')
    label(f'exact{k}')
    comment('near the end of the output')
    w(f'SUBQ    $32, {X}'); w(f'CMPQ    {X}, {mem(k, "lane_oend")}'); w(f'JHI     bad{k}')
    label(f'by1{k}')
    w(f'MOVBLZX ({O})(BX*1), {X}'); w(f'MOVB    {X}, ({O})'); w(f'ADDQ    $1, {O}'); w('SUBL    $1, CX'); w(f'JNE     by1{k}')
    label(f'done{k}')
    w(f'MOVQ    {S}, {mem(k, "lane_p")}'); refill(S, W); restore(); w(f'JMP     {nxt}')
    label(f'near{k}')
    comment('distance < length, or a distance that needs the second table')
    save(); w(f'MOVQ    {mem(k, "lane_p")}, {S}'); w('TESTQ   BX, BX'); w(f'JLT     copy{k}'); w(f'JMP     dist{k}')
    label(f'bad{k}')
    w(f'MOVQ    ${k}+const_maxLanes, BX'); w(f'JMP     quit{k}')
    comment('end of block or invalid code')
    label(f'leave{k}')
    w(f'MOVQ    ${k}, BX')
    label(f'quit{k}')
    w(f'MOVQ    {S}, {mem(k, "lane_p")}'); restore()
    if k + 1 < n:
        comment('the lanes after this one have literals that are not counted yet')
    for j in range(k + 1, n):
        S = 'CX' if WIDE else REG[j][2]
        used(j, S); w(f'ADDQ    {S}, {mem(j, "lane_p")}')
    w('JMP     out')

def function(name, n, lits):
    out.append(f'\n// func {name}(z *laneSet) int')
    out.append(f'TEXT ·{name}(SB), NOSPLIT, $24-16')
    w('MOVQ    z+0(FP), R13')
    if WIDE: w('MOVQ    $1, R14'); w('SHLQ    $63, R14')
    for k in range(n):
        O, W, S = REG[k]
        w(f'MOVQ    {mem(k, "lane_o")}, {O}'); w(f'MOVQ    {mem(k, "lane_p")}, {S}'); refill(S, W)
    w('PCALIGN $32')
    label('turn')
    for k in range(n):
        w(f'CMPQ    {REG[k][0]}, {mem(k, "lane_lim")}'); w(f'JHI     full{k}')
    for i in range((LITLOOKS if lits else LOOKS) - 1):
        for k in range(n): look(k, i == 0)
    for k in range(n):
        label(f'last{k}'); last_look(k, lits)
    w('JMP     turn')
    for k in range(n): slow(k, n)
    out.append('')
    for k in range(n):
        label(f'full{k}'); w(f'MOVQ    ${k}, BX')
        if k + 1 < n: w('JMP     out')
    label('out')
    for k in range(n): w(f'MOVQ    {REG[k][0]}, {mem(k, "lane_o")}')
    w('VZEROUPPER'); w('MOVQ    BX, ret+8(FP)'); w('RET')

LEN_BASE = [3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258]
LEN_EXTRA = [0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0]

def data(name, vals, size, per=1):
    for i, v in enumerate(vals):
        out.append(f'DATA {name}<>+{i*size}(SB)/{size}, ${v}')
    out.append(f'GLOBL {name}<>(SB), RODATA|NOPTR, ${len(vals)*size}\n')

print('''// Code generated by tools/gen_inflate_amd64.py. DO NOT EDIT.

#include "go_asm.h"
#include "textflag.h"
''')
data('zero', ['0'], 4)
data('null', ['const_distNull'], 4)
out.append('// length base | extra bits << 16, by length symbol - 257')
data('lengths', [hex(b | x << 16) for b, x in zip(LEN_BASE, LEN_EXTRA)] + ['0'] * 3, 4)
out.append('// pattern row d: shuffle that repeats the first d bytes; period d: the\n// largest multiple of d that fits 16 bytes')
rows = []
for d in range(16):
    r = [i % d if d else 0 for i in range(16)]
    rows += [hex(int.from_bytes(bytes(r[j:j+8]), 'little')) for j in (0, 8)]
data('pattern', rows, 8)
data('period', [16 // d * d if d else 0 for d in range(16)], 1)
for n in range(1, 5): function(f'fast{n}', n, False)
for n in range(1, 5): function(f'lits{n}', n, True)
REG, WIDE = REG2, True
for n in range(1, 6): function(f'wide{n}', n, False)
for n in range(1, 6): function(f'wlits{n}', n, True)
out.append('''
// func cpuid(leaf, sub uint32) (eax, ebx, ecx, edx uint32)
TEXT ·cpuid(SB), NOSPLIT, $0-24
	MOVL    leaf+0(FP), AX
	MOVL    sub+4(FP), CX
	CPUID
	MOVL    AX, eax+8(FP)
	MOVL    BX, ebx+12(FP)
	MOVL    CX, ecx+16(FP)
	MOVL    DX, edx+20(FP)
	RET

// func xgetbv() uint32
TEXT ·xgetbv(SB), NOSPLIT, $0-4
	XORL    CX, CX
	XGETBV
	MOVL    AX, ret+0(FP)
	RET''')
print('\n'.join(out))
