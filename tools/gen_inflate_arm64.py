#!/usr/bin/env python3
"""Generates inflate_arm64.s:  python3 tools/gen_inflate_arm64.py > inflate_arm64.s

The loops decode 1-6 DEFLATE streams ("lanes"), see inflate.go for the idea
and the format of the table entries. One turn of fastN advances each lane by
one step:

    look up a literal entry (one or two literals)
    look up a literal entry
    look up a literal entry or a match, copy the match

A lookup that finds a match advances nothing, the next one finds it again; a
literal in the third place is followed by a copy of length 0. The only
branches are those for the rare cases: symbols that need a second table or a
long copy, overlapping copies, the end of a DEFLATE block and the end of the
output. litsN is the same with five literal lookups and no match, for data
with few matches; a match takes the path for special symbols.

A step is a chain of about 40 cycles, in which each lookup waits for the one
before, but only about 60 instructions. Processors with a large window (Apple
M series, Neoverse) run the steps of the other lanes in the meantime although
they stand one after the other in the program, so there is no need to
interleave them by hand as in the AMD64 version, and with 31 registers the
state of six lanes fits: P (position of the next input bit, counted from
address 0), O (address of the next output byte) and T (the lane with its
tables). The registers below are common to all lanes.
"""
LANES = 6
LOOKS, LITLOOKS = 3, 5
P = ['R1', 'R2', 'R3', 'R4', 'R5', 'R6']
O = ['R7', 'R8', 'R9', 'R10', 'R11', 'R12']
T = ['R0', 'R13', 'R14', 'R15', 'R16', 'R17']
W, S, E, A, B, C, D, ONES = 'R19', 'R20', 'R21', 'R22', 'R23', 'R24', 'R25', 'R26'  # R18, R27-R30 are taken
out = []


def w(s): out.append('\t' + s)
def label(s): out.append(s + ':')
def comment(s): out.append('\t// ' + s)


def refill(k):
    """W = the next 57 or more bits."""
    w(f'LSR     $3, {P[k]}, {A}'); w(f'MOVD    ({A}), {W}'); w(f'AND     $7, {P[k]}, {A}'); w(f'LSR     {A}, {W}, {W}')


def entry(k):
    """E = entry of the next literal code; its bits are used."""
    w(f'AND     $const_litMask, {W}, {A}'); w(f'MOVWU   ({T[k]})({A}<<2), {E}'); w(f'LSR     {E}, {W}, {W}')


def literals(k):
    """Write the two bytes of the entry, advance by the number of literals."""
    w(f'LSR     $16, {E}, {B}'); w(f'MOVH    {B}, ({O[k]})'); w(f'UBFX    $8, {E}, $2, {A}'); w(f'ADD     {A}, {O[k]}, {O[k]}')


def bits(n, dst):
    """dst = the low n bits of W (n: register, modulo 64)."""
    w(f'LSL     {n}, {ONES}, {dst}'); w(f'BIC     {dst}, {W}, {dst}')


def distance(neg):
    """neg = minus the distance of entry D, with its extra bits from W."""
    bits(D, A); w(f'LSR     $8, {D}, {neg}'); w(f'LSR     {neg}, {A}, {A}'); w(f'ASR     $16, {D}, {neg}'); w(f'SUB     {A}, {neg}, {neg}')


def dist_entry(k):
    """D = first-level entry of the distance code in W, sign-extended."""
    w(f'MOVD    $const_litSize, {A}'); w(f'BFXIL   $0, {W}, $const_distBits, {A}'); w(f'MOVW    ({T[k]})({A}<<2), {D}')


def step(k, n, lits):
    label(f'lane{k}')
    w(f'MOVD    lane_lim({T[k]}), {A}'); w(f'CMP     {A}, {O[k]}'); w(f'BHI     full{k}')
    refill(k)
    for i in range((LITLOOKS if lits else LOOKS) - 1):
        entry(k); literals(k)
        w(f'MOVD    {E}, {S}' if i == 0 else f'ADD     {E}, {S}, {S}')
    entry(k); w(f'ADD     {E}, {S}, {S}')
    if lits:
        w(f'TBNZ    $7, {E}, special{k}'); literals(k)
        w(f'AND     $63, {S}, {S}'); w(f'ADD     {S}, {P[k]}, {P[k]}')
        return
    w(f'TBNZ    $6, {E}, special{k}'); literals(k)
    comment('B = length and bits << 8 of a match, else 0')
    w(f'TST     $0x80, {E}'); w(f'CSEL    NE, {B}, ZR, {B}')
    w(f'LSR     $8, {B}, {C}'); w(f'LSR     {C}, {W}, {W}'); w(f'ADD     {C}, {S}, {S}'); w(f'AND     $0xff, {B}, {B}')
    dist_entry(k); w(f'CSEL    NE, {D}, ZR, {D}'); w(f'ADD     {D}, {S}, {S}')
    distance(C)
    w(f'AND     $63, {S}, {S}'); w(f'ADD     {S}, {P[k]}, {P[k]}')
    comment('C = - distance: the copy must not overlap its source')
    w(f'ADDS    {B}, {C}, {A}'); w(f'BGT     near{k}')
    w(f'ADD     {C}, {O[k]}, {A}'); w(f'FLDPQ   ({A}), (F0, F1)'); w(f'FLDPQ   32({A}), (F2, F3)')
    w(f'FSTPQ   (F0, F1), ({O[k]})'); w(f'FSTPQ   (F2, F3), 32({O[k]})')
    w(f'ADD     {B}, {O[k]}, {O[k]}')


def slow(k, n):
    """The rare cases of lane k."""
    nxt = f'lane{k+1}' if k + 1 < n else 'lane0'
    Ok, Pk, Tk = O[k], P[k], T[k]
    out.append('')
    comment(f'lane {k}: a special symbol (or a match, in litsN); E = entry')
    label(f'special{k}')
    w(f'AND     $63, {S}, {S}'); w(f'ADD     {S}, {Pk}, {Pk}'); refill(k)
    w(f'LSR     $16, {E}, {C}'); w(f'TBZ     $6, {E}, match{k}')
    w(f'TBNZ    $15, {C}, sub{k}'); w(f'CMP     $0x4000, {C}'); w(f'BLO     leave{k}'); w(f'B       long{k}')
    label(f'sub{k}')
    comment('second-level table')
    w(f'UBFX    $12, {C}, $3, {A}'); w(f'ADD     $1, {A}, {A}'); w(f'LSR     $const_litBits, {W}, {W}'); w(f'ADD     $const_litBits, {Pk}, {Pk}')
    bits(A, D); w(f'AND     $0xfff, {C}, {C}'); w(f'ADD     {C}, {D}, {D}')
    w(f'MOVWU   ({Tk})({D}<<2), {E}'); w(f'LSR     $16, {E}, {C}')
    w(f'TBNZ    $6, {E}, subx{k}'); w(f'TBNZ    $7, {E}, match{k}')
    w(f'MOVB    {C}, ({Ok})'); w(f'ADD     $1, {Ok}, {Ok}'); w(f'AND     $63, {E}, {E}'); w(f'ADD     {E}, {Pk}, {Pk}'); w(f'B       {nxt}')
    label(f'subx{k}')
    w(f'CMP     $0x4000, {C}'); w(f'BHS     long{k}'); w(f'SUB     $const_litBits, {Pk}, {Pk}'); w(f'B       leave{k}')
    label(f'match{k}')
    comment('C = length, bits << 8')
    w(f'LSR     $8, {C}, {A}'); w(f'AND     $0xff, {C}, {B}'); w(f'LSR     {A}, {W}, {W}'); w(f'ADD     {A}, {Pk}, {Pk}'); w(f'B       dist{k}')
    label(f'long{k}')
    comment('length symbol << 4 | code bits')
    w(f'AND     $15, {C}, {A}'); w(f'LSR     {A}, {W}, {W}'); w(f'ADD     {A}, {Pk}, {Pk}')
    w(f'UBFX    $4, {C}, $5, {C}'); w(f'MOVD    $lengths<>(SB), {A}'); w(f'MOVWU   ({A})({C}<<2), {A}')
    w(f'AND     $0xffff, {A}, {B}'); w(f'LSR     $16, {A}, {A}'); bits(A, C); w(f'ADD     {C}, {B}, {B}')
    w(f'LSR     {A}, {W}, {W}'); w(f'ADD     {A}, {Pk}, {Pk}')
    label(f'dist{k}')
    dist_entry(k); w(f'TBNZ    $63, {D}, found{k}')
    w(f'MOVD    $0x7fff0000, {A}'); w(f'CMP     {A}, {D}'); w(f'BEQ     bad{k}')
    w(f'LSR     $const_distBits, {W}, {W}'); w(f'ADD     $const_distBits, {Pk}, {Pk}'); w(f'LSR     $8, {D}, {A}'); bits(A, C)
    w(f'LSR     $16, {D}, {D}'); w(f'ADD     {C}, {D}, {D}'); w(f'ADD     $const_litSize, {D}, {D}'); w(f'MOVW    ({Tk})({D}<<2), {D}'); w(f'TBZ     $63, {D}, bad{k}')
    label(f'found{k}')
    w(f'AND     $63, {D}, {A}'); w(f'ADD     {A}, {Pk}, {Pk}'); distance(C)
    label(f'copy{k}')
    comment('C = - distance, B = length')
    w(f'ADD     $32, {B}, {A}'); w(f'ADD     {Ok}, {A}, {A}'); w(f'MOVD    lane_oend({Tk}), {D}'); w(f'CMP     {D}, {A}'); w(f'BHI     exact{k}')
    w(f'ADD     {Ok}, {B}, {B}'); w(f'CMN     $32, {C}'); w(f'BGT     lt32{k}')
    label(f'by32{k}')
    w(f'ADD     {C}, {Ok}, {A}'); w(f'FLDPQ   ({A}), (F0, F1)'); w(f'FSTPQ   (F0, F1), ({Ok})'); w(f'ADD     $32, {Ok}, {Ok}'); w(f'CMP     {B}, {Ok}'); w(f'BLO     by32{k}')
    w(f'MOVD    {B}, {Ok}'); w(f'B       {nxt}')
    label(f'lt32{k}')
    w(f'CMN     $16, {C}'); w(f'BGT     lt16{k}')
    label(f'by16{k}')
    w(f'ADD     {C}, {Ok}, {A}'); w(f'FMOVQ   ({A}), F0'); w(f'FMOVQ   F0, ({Ok})'); w(f'ADD     $16, {Ok}, {Ok}'); w(f'CMP     {B}, {Ok}'); w(f'BLO     by16{k}')
    w(f'MOVD    {B}, {Ok}'); w(f'B       {nxt}')
    label(f'lt16{k}')
    comment('repeat a pattern of 1-15 bytes')
    w(f'ADD     {C}, {Ok}, {A}'); w(f'FMOVQ   ({A}), F0'); w(f'NEG     {C}, {C}')
    w(f'MOVD    $pattern<>(SB), {A}'); w(f'ADD     {C}<<4, {A}, {A}'); w(f'FMOVQ   ({A}), F1'); w('VTBL    V1.B16, [V0.B16], V0.B16')
    w(f'MOVD    $period<>(SB), {A}'); w(f'MOVBU   ({A})({C}), {C}')
    label(f'rep{k}')
    w(f'FMOVQ   F0, ({Ok})'); w(f'ADD     {C}, {Ok}, {Ok}'); w(f'CMP     {B}, {Ok}'); w(f'BLO     rep{k}')
    w(f'MOVD    {B}, {Ok}'); w(f'B       {nxt}')
    label(f'exact{k}')
    comment('near the end of the output')
    w(f'SUB     $32, {A}, {A}'); w(f'CMP     {D}, {A}'); w(f'BHI     bad{k}')
    label(f'by1{k}')
    w(f'MOVBU   ({Ok})({C}), {A}'); w(f'MOVB    {A}, ({Ok})'); w(f'ADD     $1, {Ok}, {Ok}'); w(f'SUBS    $1, {B}, {B}'); w(f'BNE     by1{k}')
    w(f'B       {nxt}')
    label(f'near{k}')
    comment('distance < length, or a distance that needs the second table')
    w(f'TBNZ    $63, {C}, copy{k}'); w(f'B       dist{k}')
    label(f'bad{k}')
    w(f'MOVD    ${k}+const_maxLanes, {A}'); w('B       out')
    label(f'leave{k}')
    comment('end of block or invalid code')
    label(f'full{k}')
    w(f'MOVD    ${k}, {A}'); w('B       out')


def function(name, n, lits):
    out.append(f'\n// func {name}(z *laneSet) int')
    out.append(f'TEXT ·{name}(SB), NOSPLIT, $0-16')
    w(f'MOVD    z+0(FP), {T[0]}')
    for k in range(1, n):
        w(f'MOVD    $lane__size, {A}') if k == 1 else None
        w(f'ADD     {A}, {T[k-1]}, {T[k]}')
    for k in range(n):
        w(f'MOVD    lane_p({T[k]}), {P[k]}'); w(f'MOVD    lane_o({T[k]}), {O[k]}')
    w(f'MOVD    $-1, {ONES}')
    w('PCALIGN $32')
    for k in range(n): step(k, n, lits)
    w('B       lane0')
    for k in range(n): slow(k, n)
    out.append('')
    label('out')
    for k in range(n):
        w(f'MOVD    {P[k]}, lane_p({T[k]})'); w(f'MOVD    {O[k]}, lane_o({T[k]})')
    w(f'MOVD    {A}, ret+8(FP)'); w('RET')


LEN_BASE = [3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258]
LEN_EXTRA = [0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0]


def data(name, vals, size):
    for i, v in enumerate(vals):
        out.append(f'DATA {name}<>+{i*size}(SB)/{size}, ${v}')
    out.append(f'GLOBL {name}<>(SB), RODATA|NOPTR, ${len(vals)*size}\n')


print('''// Code generated by tools/gen_inflate_arm64.py. DO NOT EDIT.

#include "go_asm.h"
#include "textflag.h"
''')
out.append('// length base | extra bits << 16, by length symbol - 257')
data('lengths', [hex(b | x << 16) for b, x in zip(LEN_BASE, LEN_EXTRA)] + ['0'] * 3, 4)
out.append('// pattern row d: shuffle that repeats the first d bytes; period d: the\n// largest multiple of d that fits 16 bytes')
rows = []
for d in range(16):
    r = [i % d if d else 0 for i in range(16)]
    rows += [hex(int.from_bytes(bytes(r[j:j+8]), 'little')) for j in (0, 8)]
data('pattern', rows, 8)
data('period', [16 // d * d if d else 0 for d in range(16)], 1)
for n in range(1, LANES + 1): function(f'fast{n}', n, False)
for n in range(1, LANES + 1): function(f'lits{n}', n, True)
print('\n'.join(out))
