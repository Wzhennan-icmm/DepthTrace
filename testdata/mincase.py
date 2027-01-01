#!/usr/bin/env python3
"""The minimal sample of the v2.2.0 test report (docs: README, "复测").

usage: mincase.py OUTDIR

case.bam: reference c (1,000 bp); a read pair whose ends both cover
c:101-200 (MAPQ 20 and 60) and a read at c:401-500 with MAPQ 255; every
base quality is 40. three.bed / four.bed: c:1-1000 without and with a name.
gap.bed: two targets with the MAPQ 255 read in the gap between them.
"""
import os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402

REFS = [("c", 1000)]


def rec(pos, name, mapq, flag=0, n=100, cigar=None, mate=None, tlen=0, q=40, ref=0):
    r = simbam.Rec(ref, pos, name, flag, mapq, cigar or [(n, "M")], ref if mate is not None else -1,
                   mate if mate is not None else -1, tlen)
    r.tags = []
    r.qual = q if isinstance(q, (bytes, str)) else bytes([q] * r.lseq)
    return r


def records(unknown_at=400):
    return [rec(100, "pair", 20, 99, mate=100, tlen=100), rec(100, "pair", 60, 147, mate=100, tlen=-100),
            rec(unknown_at, "unknown", 255)]


def write(path, recs, refs=REFS):
    recs = sorted(recs, key=lambda r: (r.ref, r.pos))  # stable: equal starts keep their order
    simbam.write_bam(path, refs, recs, rgs=[("rg", "case")])
    simbam.write_bai(path + ".bai", refs, recs)
    return path


def make(out):
    os.makedirs(out, exist_ok=True)
    write(os.path.join(out, "case.bam"), records())
    for name, text in (("three.bed", "c\t0\t1000\n"), ("four.bed", "c\t0\t1000\tsegment\n"),
                       ("gap.bed", "c\t100\t200\tone\nc\t700\t800\ttwo\n")):
        with open(os.path.join(out, name), "w") as f:
            f.write(text)
    return out


if __name__ == "__main__":
    make(sys.argv[1])
