#!/usr/bin/env python3
"""Simulated 30x short-read BAM with realistic content for decoder benchmarks.

Unlike bigbench_gen.py (uniformly random bytes), reads are copied from a
random 20-Mb reference with 0.5% substitutions, packed as 4-bit base codes,
and base qualities are binned like NovaSeq (2/12/23/37). Overlapping reads
therefore share sequence inside a BGZF block, as in real BAM files.
Usage: realbench_gen.py out.bam
"""
import os, struct, sys, zlib
from multiprocessing import Pool
import numpy as np

rng = np.random.default_rng(21)
L, DEPTH, RL = 20_000_000, 30, 150
CODES = np.array([1, 2, 4, 8], dtype=np.uint8)  # A C G T


def reg2bin(b, e):
    e -= 1
    for s, t in ((14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)):
        if b >> s == e >> s:
            return t + (b >> s)
    return 0


RAW = b""


def comp(i):
    d = RAW[i:i + 65280]
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    cd = c.compress(d) + c.flush()
    return struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(cd) + 25) + cd + struct.pack("<II", zlib.crc32(d) & 0xffffffff, len(d))


def main(path):
    ref = CODES[rng.integers(0, 4, L + 400)]
    n = DEPTH * L // RL
    pos = np.sort(rng.integers(0, L - 400, n))
    hdr = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:%d\n@RG\tID:L1\tSM:REAL30X\n" % L
    out = bytearray(b"BAM\x01" + struct.pack("<i", len(hdr)) + hdr + struct.pack("<i", 1) + struct.pack("<i", 5) + b"chr1\x00" + struct.pack("<i", L))
    cig = struct.pack("<I", RL << 4)
    qv = np.array([2, 12, 23, 37], dtype=np.uint8)
    CH = 200_000
    for c0 in range(0, n, CH):
        p = pos[c0:c0 + CH]
        m = len(p)
        seq = ref[p[:, None] + np.arange(RL)]
        err = rng.random((m, RL)) < 0.005
        seq[err] = CODES[rng.integers(0, 4, int(err.sum()))]
        packed = (seq[:, 0::2] << 4) | seq[:, 1::2]
        qual = qv[np.searchsorted([0.02, 0.06, 0.16], rng.random((m, RL)))]
        mapq = rng.choice(np.array([60] * 18 + [0, 23], dtype=np.uint8), m)
        for j in range(m):
            i = c0 + j
            pp = int(p[j])
            name = b"A00123:45:HXXYYDSX3:1:%d:%d:%d\x00" % (1101 + (i % 300), (i * 7919) % 32000, (i * 104729) % 32000)
            tags = b"NMC\x01ASC" + bytes([RL - 6]) + b"XSC\x00RGZL1\x00"
            core = struct.pack("<iiBBHHHiiii", 0, pp, len(name), int(mapq[j]), reg2bin(pp, pp + RL), 1, 99 if i & 1 else 147, RL, 0, pp + 200, 350 if i & 1 else -350)
            rec = core + name + cig + packed[j].tobytes() + qual[j].tobytes() + tags
            out += struct.pack("<i", len(rec)) + rec
    global RAW
    RAW = bytes(out)
    del out
    print("records", n, "uncompressed MB", len(RAW) / 1e6, flush=True)
    with Pool(2) as pl:
        blocks = pl.map(comp, range(0, len(RAW), 65280), chunksize=64)
    with open(path, "wb") as f:
        for b in blocks:
            f.write(b)
        f.write(bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
    print("BAM MB", os.path.getsize(path) / 1e6)


if __name__ == "__main__":
    main(sys.argv[1])
