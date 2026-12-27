#!/usr/bin/env python3
"""Simulated long-read (ONT-like) BAM for benchmarks.

One 10-Mb chromosome at about 30x. Read lengths are log-normal (median
about 12 kb) with 1% ultra-long reads of 100-300 kb. Each alignment has an
indel about every 25 bp, so CIGAR strings hold hundreds to thousands of
operations, as in real nanopore data. Usage: longread_gen.py out.bam
Index it afterwards with `depthtrace index out.bam`.
"""
import struct, sys, zlib
import numpy as np

rng = np.random.default_rng(11)
L = 10_000_000
DEPTH = 30
NAME = b"chrL"


def bgzf_block(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    comp = c.compress(data) + c.flush()
    bsize = len(comp) + 25
    hdr = struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, bsize)
    return hdr + comp + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data))


def main(out):
    lens = []
    total = 0
    while total < L * DEPTH:
        if rng.random() < 0.01:
            n = int(rng.integers(100_000, 300_000))
        else:
            n = int(min(max(rng.lognormal(np.log(12_000), 0.6), 500), 90_000))
        lens.append(n)
        total += n
    starts = np.sort(rng.integers(-50_000, L, len(lens)))
    reads = []
    for i, (s, n) in enumerate(zip(starts, lens)):
        s = int(s)
        e = s + n
        if e <= 0:
            continue
        s, e = max(s, 0), min(e, L)
        if e - s < 200:
            continue
        reads.append((s, e - s, i))
    reads.sort()
    codes = np.array([1, 2, 4, 8], dtype=np.uint8)
    ref = codes[rng.integers(0, 4, L + 400_000)]
    text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrL\tLN:%d\n@RG\tID:ont\tSM:ONT_SIM\n" % L
    head = b"BAM\x01" + struct.pack("<i", len(text)) + text + struct.pack("<i", 1)
    head += struct.pack("<i", len(NAME) + 1) + NAME + b"\x00" + struct.pack("<i", L)
    buf = bytearray(head)
    blocks = []
    with open(out, "wb") as f:
        def flush(force=False):
            nonlocal buf
            while len(buf) >= 65280 or (force and buf):
                f.write(bgzf_block(bytes(buf[:65280])))
                buf = buf[65280:]
        flush(True)
        for k, (pos, ref_len, idx) in enumerate(reads):
            # CIGAR: blocks of M separated by 1-3 bp I or D about every 25 bp
            k = ref_len // 20 + 8
            m = rng.integers(5, 45, k)
            g = rng.integers(1, 4, k)
            isdel = rng.random(k) < 0.5
            unit_ref = m + np.where(isdel, g, 0)
            cum = np.cumsum(unit_ref)
            n_units = int(np.searchsorted(cum, ref_len)) + 1
            while n_units > k:  # rare: extend
                extra = rng.integers(5, 45, k)
                m = np.concatenate([m, extra]); g = np.concatenate([g, rng.integers(1, 4, k)])
                isdel = np.concatenate([isdel, rng.random(k) < 0.5])
                unit_ref = m + np.where(isdel, g, 0); cum = np.cumsum(unit_ref)
                n_units = int(np.searchsorted(cum, ref_len)) + 1
                k = len(m)
            m, g, isdel = m[:n_units].copy(), g[:n_units].copy(), isdel[:n_units]
            before = int(cum[n_units - 2]) if n_units > 1 else 0
            m[-1] = ref_len - before  # last M ends the read exactly
            if m[-1] <= 0:
                m[-1] = 1
            vals = np.empty(2 * n_units - 1, dtype=np.uint32)
            vals[0::2] = (m.astype(np.uint32) << 4)
            gt = np.where(isdel[:-1], 2, 1).astype(np.uint32)
            vals[1::2] = (g[:-1].astype(np.uint32) << 4) | gt
            ops_ref = int(m.sum() + np.where(isdel[:-1], g[:-1], 0).sum())
            ref_len = ops_ref
            qlen = int(m.sum() + np.where(isdel[:-1], 0, g[:-1]).sum())
            nm = int(g[:-1].sum()) + qlen // 20
            ncig = len(vals)
            cig = vals.astype("<u4").tobytes()
            name = b"lr%07d" % idx
            # read bases: the reference with about 8% errors, 4-bit packed
            sq = ref[pos:pos + qlen].copy()
            if len(sq) < qlen:
                sq = np.concatenate([sq, codes[rng.integers(0, 4, qlen - len(sq))]])
            err = rng.random(qlen) < 0.08
            sq[err] = codes[rng.integers(0, 4, int(err.sum()))]
            if qlen % 2:
                sq = np.append(sq, 0)
            seq = ((sq[0::2] << 4) | sq[1::2]).astype(np.uint8).tobytes()
            qual = np.clip(rng.normal(18, 7, qlen), 2, 50).astype(np.uint8).tobytes()
            tags = b"NMi" + struct.pack("<i", nm) + b"RGZont\x00"
            flag = 16 if idx % 2 else 0
            if ncig > 65535:  # never with these lengths, kept for safety
                raise SystemExit("CIGAR too long")
            core = struct.pack("<iiBBHHHiiii", 0, pos, len(name) + 1, 60, 4680, ncig, flag, qlen, -1, -1, 0)
            rec = core + name + b"\x00" + cig + seq + qual + tags
            buf += struct.pack("<i", len(rec)) + rec
            flush()
        flush(True)
        f.write(bgzf_block(b""))
    print(out, len(reads), "reads")


if __name__ == "__main__":
    main(sys.argv[1])
