#!/usr/bin/env python3
"""Independent BAM / BAI / CSI writer, read simulator and depth oracle.

Written from the SAM/BAM specification (SAMv1 sections 4-5, CSIv1), sharing
no code with the Go implementation, so the Go reader is validated against an
independent producer. The oracle computes depth directly from the simulated
alignments (never from BAM bytes).
"""
import os
import pickle
import random
import struct
import sys
import zlib

try:
    import numpy as np
except ImportError:  # writing files works without
    np = None

OPS = "MIDNSHP=X"
REF_CONSUME = set("MDN=X")
QUERY_CONSUME = set("MIS=X")

# ---------------------------------------------------------------- binning

def reg2bin(beg, end, min_shift=14, depth=5):
    end -= 1
    s = min_shift
    t = ((1 << (depth * 3)) - 1) // 7
    for l in range(depth, 0, -1):
        if beg >> s == end >> s:
            return t + (beg >> s)
        s += 3
        t -= 1 << ((l - 1) * 3)
    return 0


def bins_at_level(beg, end, level, min_shift, depth):
    """All bins of one level overlapping [beg, end)."""
    s = min_shift + 3 * (depth - level)
    first = ((1 << (3 * level)) - 1) // 7
    return range(first + (beg >> s), first + ((end - 1) >> s) + 1)

# ---------------------------------------------------------------- BGZF

EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def bgzf_block(data, level):
    c = zlib.compressobj(level, zlib.DEFLATED, -15)
    cdata = c.compress(data) + c.flush()
    bsize = len(cdata) + 25
    hdr = struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, bsize)
    return hdr + cdata + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data))


class BgzfWriter:
    def __init__(self, path, block_size=65280, level=6):
        self.f = open(path, "wb")
        self.buf = bytearray()
        self.coff = 0
        self.bs = block_size
        self.level = level

    def tell(self):
        return (self.coff << 16) | len(self.buf)

    def write(self, data):
        mv = memoryview(data)
        while len(mv):
            room = self.bs - len(self.buf)
            self.buf += mv[:room]
            mv = mv[room:]
            if len(self.buf) >= self.bs:
                self.flush()

    def flush(self):
        if self.buf:
            blk = bgzf_block(bytes(self.buf), self.level)
            self.f.write(blk)
            self.coff += len(blk)
            self.buf = bytearray()

    def close(self):
        self.flush()
        self.f.write(EOF_BLOCK)
        self.f.close()

# ---------------------------------------------------------------- records

class Rec:
    __slots__ = ("ref", "pos", "name", "flag", "mapq", "cigar", "next_ref", "next_pos",
                 "tlen", "use_cg", "lseq", "rend", "blocks", "blocks_del", "voff", "vend", "tags", "qual")

    def __init__(self, ref, pos, name, flag, mapq, cigar, next_ref=-1, next_pos=-1, tlen=0, use_cg=False,
                 seq_star=False):
        self.ref, self.pos, self.name, self.flag, self.mapq = ref, pos, name, flag, mapq
        self.cigar = cigar  # list of (len, op)
        self.next_ref, self.next_pos, self.tlen, self.use_cg = next_ref, next_pos, tlen, use_cg
        self.lseq = 0 if seq_star else sum(l for l, o in cigar if o in QUERY_CONSUME)
        x = pos
        self.blocks, self.blocks_del = [], []
        for l, o in cigar:
            if o in "M=X":
                self.blocks.append((x, x + l))
                self.blocks_del.append((x, x + l))
            elif o == "D":
                self.blocks_del.append((x, x + l))
            if o in REF_CONSUME:
                x += l
        self.rend = x if (x > pos and not flag & 4) else pos + 1
        self.tags = None
        self.qual = None  # None: default qualities 30..39; "*": no qualities; or bytes

    def encode(self, rng):
        cig = self.cigar
        tl = self.tags if self.tags is not None else [("NM", "C", 0), ("RG", "Z", "grp1")]
        ref_len = sum(l for l, o in cig if o in REF_CONSUME)
        if self.use_cg:
            real = [l << 4 | OPS.index(o) for l, o in cig]
            k = len(tl) // 2  # CG between the other tags
            tl = tl[:k] + [("CG", "B", ("I", real))] + tl[k:]
            cig = [(self.lseq, "S"), (ref_len, "N")]
        tags = encode_tags(tl)
        name = self.name.encode() + b"\x00"
        bin_ = reg2bin(max(self.pos, 0), max(self.rend, 1)) & 0xFFFF if self.ref >= 0 else 4680
        core = struct.pack("<iiBBHHHiiii", self.ref, self.pos, len(name), self.mapq, bin_, len(cig),
                           self.flag, self.lseq, self.next_ref, self.next_pos, self.tlen)
        cigb = b"".join(struct.pack("<I", l << 4 | OPS.index(o)) for l, o in cig)
        seq = bytes(rng.getrandbits(8) for _ in range((self.lseq + 1) // 2)) if self.lseq < 200 else \
            os.urandom((self.lseq + 1) // 2)
        q = getattr(self, "qual", None)
        if not self.lseq:
            qual = b""
        elif q == "*":
            qual = b"\xff" * self.lseq
        elif q is not None:
            qual = bytes(q)
        else:
            qual = bytes([30 + (i % 10) for i in range(self.lseq)])
        data = core + name + cigb + seq + qual + tags
        return struct.pack("<i", len(data)) + data


INT_RANGES = {"c": (-128, 127), "C": (0, 255), "s": (-32768, 32767), "S": (0, 65535),
              "i": (-2 ** 31, 2 ** 31 - 1), "I": (0, 2 ** 32 - 1)}
INT_FMT = {"c": "<b", "C": "<B", "s": "<h", "S": "<H", "i": "<i", "I": "<I"}
B_FMT = {"c": "b", "C": "B", "s": "h", "S": "H", "i": "i", "I": "I", "f": "f"}


def encode_tags(tags):
    out = []
    for key, typ, v in tags:
        k = key.encode()
        if typ in INT_FMT:
            out.append(k + typ.encode() + struct.pack(INT_FMT[typ], v))
        elif typ == "A":
            out.append(k + b"A" + v.encode())
        elif typ in "ZH":
            out.append(k + typ.encode() + v.encode() + b"\x00")
        elif typ == "f":
            out.append(k + b"f" + struct.pack("<f", v))
        elif typ == "B":
            sub, vals = v
            out.append(k + b"B" + sub.encode() + struct.pack("<I", len(vals)) +
                       struct.pack("<%d%s" % (len(vals), B_FMT[sub]), *vals))
        else:
            raise ValueError(typ)
    return b"".join(out)


def cig_stats(cig):
    """aligned (M/=/X), inserted, deleted bases, indel events, X bases, any M."""
    aln = ins = dl = gaps = diff = 0
    has_m = False
    for l, o in cig:
        if l == 0:
            continue
        if o == "M":
            aln += l
            has_m = True
        elif o == "=":
            aln += l
        elif o == "X":
            aln += l
            diff += l
        elif o == "I":
            ins += l
            gaps += 1
        elif o == "D":
            dl += l
            gaps += 1
    return aln, ins, dl, gaps, diff, has_m


def f32(v):
    return struct.unpack("<f", struct.pack("<f", v))[0]


def assign_tags(recs, seed):
    """Optional fields in the style of different aligners (BWA, Bowtie2, STAR,
    HISAT2, bwa aln, minimap2, none), with random integer types and order."""
    rng = random.Random(seed * 7919 + 17)

    def it(key, v):
        return (key, rng.choice([t for t, (lo, hi) in INT_RANGES.items() if lo <= v <= hi]), v)

    for r in recs:
        if r.ref < 0 or r.flag & 4:
            continue
        aln, ins, dl, gaps, diff, has_m = cig_stats(r.cigar)
        m_bases = aln - diff - sum(l for l, o in r.cigar if o == "=")
        err = rng.choice([0, 0.002, 0.01, 0.03, 0.06, 0.1, 0.15, 0.25])
        mism = diff + sum(1 for _ in range(m_bases) if rng.random() < err) if m_bases < 400 else \
            diff + int(m_bases * err * rng.uniform(0.8, 1.2))
        nm = mism + ins + dl
        if rng.random() < 0.01:
            nm = rng.randint(0, ins + dl)  # inconsistent NM: clamps to 0 mismatches
        style = "minimap2" if r.use_cg or aln > 1500 and rng.random() < 0.8 else \
            rng.choice(["bwa"] * 6 + ["bowtie2"] * 3 + ["star"] * 2 + ["hisat2"] * 2 + ["bwa_aln"] * 2 + ["minimap2"] * 4 + ["none"])
        t = [("RG", "Z", "grp1")]
        if style == "bwa":
            sc = aln - 4 * mism - 6 * gaps
            t += [it("NM", nm), ("MD", "Z", "%d" % aln), it("AS", sc)]
            u = rng.random()
            t.append(it("XS", 0 if u < 0.55 else (sc if u < 0.75 else sc - rng.randint(1, 40))))
            if rng.random() < 0.2:
                t.append(("XA", "Z", "chrB,+%d,%dM,%d;" % (rng.randint(1, 9999), aln, rng.randint(0, 5))))
            if r.flag & 0x800 or rng.random() < 0.05:
                t.append(("SA", "Z", "chrA,%d,+,50S100M,60,0;" % rng.randint(1, 9999)))
        elif style == "bowtie2":
            sc = -(6 * mism + 5 * gaps + 3 * (ins + dl))
            t += [it("AS", sc), it("XN", 0), it("XM", mism), it("XO", gaps), it("XG", ins + dl), it("NM", nm), ("YT", "Z", "CP")]
            if rng.random() < 0.45:
                t.append(it("XS", sc if rng.random() < 0.5 else sc - rng.randint(1, 30)))
        elif style == "star":
            nh = 1 if rng.random() < 0.75 else rng.randint(2, 6)
            t += [it("NH", nh), it("HI", rng.randint(1, nh)), it("AS", aln - mism), it("nM", mism)]
        elif style == "hisat2":
            t += [it("AS", -6 * mism), it("XN", 0), it("XM", mism), it("XO", gaps), it("XG", ins + dl), it("NM", nm),
                  ("YT", "Z", "UU"), it("NH", 1 if rng.random() < 0.8 else rng.randint(2, 5))]
            if rng.random() < 0.5:
                t.append(("XS", "A", rng.choice("+-")))  # strand, not a score
            if rng.random() < 0.3:
                t.append(it("ZS", -6 * mism - rng.randint(0, 12)))
        elif style == "bwa_aln":
            xt = rng.choice("UUUUUUURRM")
            x0 = 1 if xt != "R" and rng.random() < 0.9 else rng.randint(2, 5)
            t += [("XT", "A", xt), it("NM", nm), it("X1", rng.randint(0, 3)), it("XM", mism),
                  it("XO", gaps), it("XG", ins + dl), ("MD", "Z", "%d" % aln)]
            if rng.random() < 0.6:  # without X0 only XT tells a repeat
                t.append(it("X0", x0))
        elif style == "minimap2":
            de = (mism + gaps) / (aln + gaps) if aln + gaps else 0.0
            if rng.random() < 0.85 or r.use_cg:
                t.append(it("NM", nm))
            t += [it("ms", max(aln - mism, 0)), it("AS", aln - 2 * mism), it("nn", 0),
                  ("tp", "A", "S" if r.flag & 0x100 else "P"), it("cm", rng.randint(1, 900)),
                  it("s1", rng.randint(30, 9000)), ("de", "f", de), it("rl", 0)]
            if not r.flag & 0x100 and rng.random() < 0.3:
                t.append(it("s2", rng.randint(0, 9000)))
            if aln > 1500 and rng.random() < 0.6:
                n = rng.randint(0, 300)
                t += [("MM", "Z", "C+m?," + ",".join("1" for _ in range(n)) + ";"),
                      ("ML", "B", ("C", [rng.randint(0, 255) for _ in range(n)]))]
        if rng.random() < 0.25:  # unrelated tags of every type
            t += [("ZH", "H", "1AE301"), ("ZF", "f", rng.uniform(-1, 1)),
                  ("ZB", "B", (rng.choice("cCsSiIf"), [rng.randint(0, 100) for _ in range(rng.randint(0, 9))])),
                  ("ZA", "A", "q"), it("ZI", rng.randint(-70000, 70000))]
        rng.shuffle(t)
        r.tags = t


def rand_cigar(rng, qlen, allow_n=False, n_max=30000):
    ops = []
    if rng.random() < 0.15:
        ops.append((rng.randint(1, 20), rng.choice("SH")))
    remaining = qlen
    while remaining > 0:
        seg = min(remaining, rng.randint(5, 90))
        r = rng.random()
        op = "M" if r < 0.75 else ("=" if r < 0.88 else "X")
        ops.append((seg, op))
        remaining -= seg
        if remaining > 0:
            r = rng.random()
            if r < 0.12:
                il = min(remaining, rng.randint(1, 8))
                ops.append((il, "I"))
                remaining -= il
            elif r < 0.27:
                ops.append((rng.randint(1, 12), "D"))
            elif allow_n and r < 0.40:
                ops.append((rng.randint(300, n_max), "N"))
            elif r < 0.29:
                ops.append((rng.randint(1, 3), "P"))
    if rng.random() < 0.15:
        ops.append((rng.randint(1, 20), "S"))
    if rng.random() < 0.05:
        ops.append((rng.randint(1, 20), "H"))
    return ops


def ref_span(cig):
    return sum(l for l, o in cig if o in REF_CONSUME)


MAPQS = [0, 1, 3, 10, 20, 30, 60, 60, 60, 60, 255]


def simulate(refs, plan, seed):
    """plan: list of (kind, ref, start, end, count)."""
    rng = random.Random(seed)
    recs = []
    nid = [0]

    def newname():
        nid[0] += 1
        return "r%d" % nid[0]

    def extra_flags():
        f = 0
        if rng.random() < 0.01:
            f |= 0x200
        return f

    for kind, ref, lo, hi, n in plan:
        L = refs[ref][1]
        for _ in range(n):
            if kind == "pair":
                rl1, rl2 = rng.choice([100, 150, 150, 151]), rng.choice([100, 150, 150])
                c1, c2 = rand_cigar(rng, rl1), rand_cigar(rng, rl2)
                ins = rng.randint(80, 600)
                p1 = rng.randint(lo, max(lo, hi - ins - 10))
                p2 = max(p1, p1 + ins - ref_span(c2))
                if p2 + ref_span(c2) > L or p1 + ref_span(c1) > L:
                    continue
                nm = newname()
                dup = 0x400 if rng.random() < 0.05 else 0
                rev = rng.random() < 0.5
                f1 = 0x1 | 0x2 | 0x40 | (0x10 if rev else 0x20) | dup | extra_flags()
                f2 = 0x1 | 0x2 | 0x80 | (0x20 if rev else 0x10) | dup | extra_flags()
                if rng.random() < 0.03:  # mate unmapped, placed at the mate's position
                    f1 = (f1 | 0x8) & ~0x2
                    f2 = (f2 | 0x4) & ~0x2
                    recs.append(Rec(ref, p1, nm, f1, rng.choice(MAPQS), c1, ref, p1, 0))
                    recs.append(Rec(ref, p1, nm, f2, 0, [], ref, p1, 0))
                    continue
                if rng.random() < 0.1:
                    f1 &= ~0x2
                    f2 &= ~0x2
                recs.append(Rec(ref, p1, nm, f1, rng.choice(MAPQS), c1, ref, p2, ins))
                recs.append(Rec(ref, p2, nm, f2, rng.choice(MAPQS), c2, ref, p1, -ins))
                if rng.random() < 0.02:  # secondary alignment, sequence '*'
                    p3 = rng.randint(lo, max(lo, hi - 200))
                    recs.append(Rec(ref, p3, nm, 0x1 | 0x40 | 0x100, 0, rand_cigar(rng, rl1), ref, p2, 0,
                                    seq_star=rng.random() < 0.5))
                if rng.random() < 0.02:  # supplementary
                    p3 = rng.randint(lo, max(lo, hi - 200))
                    cs = [(50, "S"), (rl1 - 50, "M")]
                    recs.append(Rec(ref, p3, nm, 0x1 | 0x40 | 0x800, rng.choice(MAPQS), cs, ref, p2, 0))
            elif kind == "single":
                rl = rng.choice([100, 150])
                c = rand_cigar(rng, rl)
                p = rng.randint(lo, max(lo, hi - ref_span(c)))
                if p + ref_span(c) > L:
                    continue
                recs.append(Rec(ref, p, newname(), extra_flags() | (0x10 if rng.random() < .5 else 0),
                                rng.choice(MAPQS), c))
            elif kind == "spliced":
                c = rand_cigar(rng, 150, allow_n=True)
                p = rng.randint(lo, max(lo, hi - ref_span(c)))
                if p + ref_span(c) > L:
                    continue
                recs.append(Rec(ref, p, newname(), 0, 60, c))
            elif kind == "long":
                rl = rng.randint(2000, 60000)
                c = rand_cigar(rng, rl)
                p = rng.randint(lo, max(lo, hi - ref_span(c)))
                if p + ref_span(c) > L:
                    continue
                recs.append(Rec(ref, p, newname(), 0, 60, c))
            elif kind == "hugecigar":  # > 65535 CIGAR operations -> CG:B:I tag
                c = []
                for k in range(34000):
                    c.append((1 + (k % 3), "="))
                    c.append((1, "X") if k % 7 else (2, "D"))
                p = rng.randint(lo, max(lo, hi - ref_span(c)))
                if p + ref_span(c) > L:
                    continue
                recs.append(Rec(ref, p, newname(), 0, 60, c, use_cg=True))
            elif kind == "edge":  # reads at chromosome start/end, incl. one overhanging the end
                rl = 150
                c = [(rl, "M")]
                for p in (0, 1, L - rl, L - rl - 1, L - 75):
                    recs.append(Rec(ref, p, newname(), 0, 60, c))
            elif kind == "unplaced":
                recs.append(Rec(-1, -1, newname(), 0x4, 0, []))
    recs.sort(key=lambda r: (r.ref if r.ref >= 0 else 1 << 40, r.pos))
    assign_tags(recs, seed)
    return recs


def write_bam(path, refs, recs, block_size=65280, level=6, flush_header=True, seed=0, rgs=None):
    rng = random.Random(seed)
    w = BgzfWriter(path, block_size, level)
    rgs = rgs or [("grp1", "SIM_SAMPLE")]
    text = "@HD\tVN:1.6\tSO:coordinate\n" + "".join("@SQ\tSN:%s\tLN:%d\n" % (n, l) for n, l in refs) + \
        "".join("@RG\tID:%s\tSM:%s\n" % rg for rg in rgs)
    tb = text.encode()
    hdr = b"BAM\x01" + struct.pack("<i", len(tb)) + tb + struct.pack("<i", len(refs))
    for n, l in refs:
        nb = n.encode() + b"\x00"
        hdr += struct.pack("<i", len(nb)) + nb + struct.pack("<i", l)
    w.write(hdr)
    if flush_header:
        w.flush()
    for r in recs:
        r.voff = w.tell()
        w.write(r.encode(rng))
        r.vend = w.tell()
    w.close()

# ---------------------------------------------------------------- indexes

def build_bins(refs, recs, min_shift, depth):
    per = [dict(bins={}, lin={}, loff={}, mapped=0, unmapped=0, beg=None, end=None) for _ in refs]
    no_coor = 0
    for r in recs:
        if r.ref < 0:
            no_coor += 1
            continue
        d = per[r.ref]
        beg, end = r.pos, r.rend
        b = reg2bin(beg, end, min_shift, depth)
        ch = d["bins"].setdefault(b, [])
        if ch and ch[-1][1] == r.voff:
            ch[-1][1] = r.vend
        else:
            ch.append([r.voff, r.vend])
        for wdw in range(beg >> min_shift, ((end - 1) >> min_shift) + 1):
            if wdw not in d["lin"] or r.voff < d["lin"][wdw]:
                d["lin"][wdw] = r.voff
        if r.flag & 4:
            d["unmapped"] += 1
        else:
            d["mapped"] += 1
        if d["beg"] is None:
            d["beg"] = r.voff
        d["end"] = r.vend
    return per, no_coor


def write_bai(path, refs, recs):
    per, no_coor = build_bins(refs, recs, 14, 5)
    out = bytearray(b"BAI\x01" + struct.pack("<i", len(refs)))
    for d in per:
        bins = d["bins"]
        nb = len(bins) + (1 if d["beg"] is not None else 0)
        out += struct.pack("<i", nb)
        for b in sorted(bins):
            out += struct.pack("<Ii", b, len(bins[b]))
            for u, v in bins[b]:
                out += struct.pack("<QQ", u, v)
        if d["beg"] is not None:
            out += struct.pack("<Ii", 37450, 2) + struct.pack("<QQQQ", d["beg"], d["end"], d["mapped"], d["unmapped"])
        lin = d["lin"]
        n = (max(lin) + 1) if lin else 0
        vals = [lin.get(i) for i in range(n)]
        # backward fill (tightest valid lower bound): empty window -> next non-empty window
        nxt = None
        for i in range(n - 1, -1, -1):
            if vals[i] is None:
                vals[i] = nxt
            else:
                nxt = vals[i]
        out += struct.pack("<i", n) + b"".join(struct.pack("<Q", v) for v in vals)
    out += struct.pack("<Q", no_coor)
    open(path, "wb").write(out)


def write_csi(path, refs, recs, min_shift, depth):
    per, no_coor = build_bins(refs, recs, min_shift, depth)
    # true loffset semantics: smallest voffset of records overlapping each bin
    for r in recs:
        if r.ref < 0:
            continue
        d = per[r.ref]
        for lvl in range(depth + 1):
            for b in bins_at_level(r.pos, r.rend, lvl, min_shift, depth):
                if b in d["bins"] and (b not in d["loff"] or r.voff < d["loff"][b]):
                    d["loff"][b] = r.voff
    meta = ((1 << (3 * (depth + 1))) - 1) // 7 + 1
    out = bytearray(b"CSI\x01" + struct.pack("<iii", min_shift, depth, 0) + struct.pack("<i", len(refs)))
    for d in per:
        bins = d["bins"]
        nb = len(bins) + (1 if d["beg"] is not None else 0)
        out += struct.pack("<i", nb)
        for b in sorted(bins):
            out += struct.pack("<IQi", b, d["loff"][b], len(bins[b]))
            for u, v in bins[b]:
                out += struct.pack("<QQ", u, v)
        if d["beg"] is not None:
            out += struct.pack("<IQi", meta, 0, 2) + struct.pack("<QQQQ", d["beg"], d["end"], d["mapped"], d["unmapped"])
    out += struct.pack("<Q", no_coor)
    w = BgzfWriter(path, 65280, 6)
    w.write(bytes(out))
    w.close()

# ---------------------------------------------------------------- oracle

def rec_qual(r):
    """Base qualities of a record, or None when it has none (QUAL '*' or no SEQ)."""
    q = getattr(r, "qual", None)
    if not r.lseq or q == "*":
        return None
    if q is None:
        return [30 + (i % 10) for i in range(r.lseq)]
    return list(q)


def counted_blocks(r, count_del=False, bq=0):
    """Merged reference blocks a record adds to depth: M/=/X bases with quality
    >= bq (every base when bq is 0 or the record has no qualities) and, with
    count_del, CIGAR D."""
    q = rec_qual(r) if bq > 0 else None
    out = []

    def push(s, e):
        if out and out[-1][1] == s:
            out[-1] = (out[-1][0], e)
        else:
            out.append((s, e))
    if r.flag & 4 and not r.cigar:
        return out
    x, qi = r.pos, 0
    for l, o in r.cigar:
        if o in "M=X":
            if q is None:
                push(x, x + l)
            else:
                k = 0
                while k < l:
                    if q[qi + k] >= bq:
                        k2 = k
                        while k2 < l and q[qi + k2] >= bq:
                            k2 += 1
                        push(x + k, x + k2)
                        k = k2
                    else:
                        k += 1
            x += l
            qi += l
        elif o == "D":
            if count_del:
                push(x, x + l)
            x += l
        elif o == "N":
            x += l
        elif o in "IS":
            qi += l
    return out


def del_spans(r):
    out, x = [], r.pos
    for l, o in r.cigar:
        if o == "D":
            out.append((x, x + l))
        if o in REF_CONSUME:
            x += l
    return out


def tag_quality(r):
    """(unique by tags, gap-compressed identity or None, aligned read bases,
    identity taken from the de tag)."""
    d = {k: (t, v) for k, t, v in (r.tags or [])}

    def ival(k):
        return d[k][1] if k in d and d[k][0] in INT_FMT else None

    uniq = True
    nh, a, x, x0 = ival("NH"), ival("AS"), ival("XS"), ival("X0")
    if nh is not None and nh > 1:
        uniq = False
    if a is not None and x is not None and x >= a:
        uniq = False
    if x0 is not None and x0 > 1:
        uniq = False
    if d.get("XT") == ("A", "R"):
        uniq = False
    aln, ins, dl, gaps, diff, has_m = cig_stats(r.cigar)
    nm = ival("NM")
    ident = None
    if nm is not None or not has_m:
        mism = nm - ins - dl if nm is not None else diff
        mism = min(max(mism, 0), aln)
        ident = (aln - mism) / (aln + gaps) if aln + gaps > 0 else 0.0
    elif "de" in d and d["de"][0] == "f":
        return uniq, 1 - f32(d["de"][1]), aln + ins, True
    return uniq, ident, aln + ins, False


def mate_key(r, multi_rg):
    if not multi_rg:
        return r.name
    rg = next((v for k, t, v in (r.tags or []) if k == "RG" and t == "Z"), "")
    return rg + "\x00" + r.name


class Oracle:
    def __init__(self, refs, recs):
        self.refs = refs
        self.by_ref = {}
        for i, r in enumerate(recs):
            if r.ref >= 0:
                self.by_ref.setdefault(r.ref, []).append(r)
        self.arr = {}
        self.qual = {}
        for t, lst in self.by_ref.items():
            pos = np.array([r.pos for r in lst], dtype=np.int64)
            end = np.array([max(r.rend, max((b[1] for b in r.blocks_del), default=0)) for r in lst],
                           dtype=np.int64)
            self.arr[t] = (pos, end)
            self.qual[t] = [tag_quality(r) for r in lst]

    def depth(self, tid, start, end, counts=None, multi_rg=False, **p):
        """Per-base depth of [start, end) under policy p (the keyword names of
        evaluate). counts (dict) receives the reads counted in the region
        ('reads') and, of the reads that pass every other condition (kept or
        dropped), those with unknown identity ('noident'), MAPQ 255
        ('mapq255') or no base qualities ('noqual')."""
        out = np.zeros(end - start + 1, dtype=np.int64)
        if counts is not None:
            counts.update(reads=0, noident=0, mapq255=0, noqual=0)
        if tid not in self.by_ref:
            return out[:-1]
        lst = self.by_ref[tid]
        pos, rend = self.arr[tid]
        idx = np.nonzero((pos < end) & (rend > start))[0]
        U, M, Q = (1 << self.REASONS.index(n) for n in ("identity_unknown", "mapq255", "base_quality_unknown"))
        # "first": the later mate counts nothing before the end of the earlier
        # one, whatever that counts there
        first = p.get("no_overlap") == "first"
        pending = {}
        for i in idx:  # file order
            r = lst[i]
            m, unknown, mq255, noqual = self.evaluate(tid, i, p)
            if m & ~(U | M | Q):
                continue
            bl = counted_blocks(r, p.get("count_del", False), p.get("bq", 0))
            none = not bl or bl[-1][1] <= start
            if none and not first:
                continue
            if counts is not None and not none:
                counts["noident"] += unknown and not m & ~U
                counts["mapq255"] += mq255 and not m & ~M
                counts["noqual"] += noqual and not m & ~Q
                counts["reads"] += m == 0
            if m:
                continue
            for s, e in bl:
                s, e = max(s, start), min(e, end)
                if s < e:
                    out[s - start] += 1
                    out[e - start] -= 1
            if p.get("no_overlap") and r.flag & 1 and not r.flag & (0x100 | 0x800):
                key = mate_key(r, multi_rg)
                pe = pending.get(key)
                end_ = r.flag & 0xC0
                if pe is not None and pe[3] != end_ and pe[2] == r.pos and pe[1] == r.next_pos:
                    del pending[key]
                    for a0, a1 in pe[0]:
                        for b0, b1 in bl:
                            s, e = max(a0, b0, start), min(a1, b1, end)
                            if s < e:
                                out[s - start] -= 1
                                out[e - start] += 1
                elif not r.flag & 8 and r.next_ref == r.ref and r.pos <= r.next_pos < r.rend:
                    pending[key] = ([(r.pos, r.rend)] if first else bl, r.pos, r.next_pos, end_)
        return np.cumsum(out[:-1])

    # ------------------------------------------------------------ policies
    REASONS = ["unmapped", "secondary", "supplementary", "duplicate", "qcfail", "flag_other", "flag_missing",
               "mapq", "mapq255", "multimap", "identity", "identity_unknown", "short", "base_quality_unknown"]
    CAUSES = ["count_deletions", "base_quality", "mate_overlap", "mate_transfer"]

    def evaluate(self, tid, i, p):
        """Failing conditions of policy p (dict) for record i of reference tid:
        (mask, identity unknown, MAPQ 255 while a threshold applies, no base
        qualities while a base-quality threshold applies)."""
        r = self.by_ref[tid][i]
        uq, ident, alnq, from_de = self.qual[tid][i]
        excl = p.get("excl", 1796) | (0x900 if p.get("primary") else 0) | (0x100 if p.get("unique") else 0)
        minq = max(p.get("mapq", 0), 1 if p.get("unique") else 0)
        hit = r.flag & excl
        m = 0
        for bit, name in ((4, "unmapped"), (0x100, "secondary"), (0x800, "supplementary"), (0x400, "duplicate"), (0x200, "qcfail")):
            if hit & bit:
                m |= 1 << self.REASONS.index(name)
        if hit & ~(4 | 0x100 | 0x800 | 0x400 | 0x200):
            m |= 1 << self.REASONS.index("flag_other")
        if r.flag & p.get("incl", 0) != p.get("incl", 0):
            m |= 1 << self.REASONS.index("flag_missing")
        if r.mapq < minq:
            m |= 1 << self.REASONS.index("mapq")
        mq255 = minq > 0 and r.mapq == 255
        if mq255 and p.get("mapq255_drop"):
            m |= 1 << self.REASONS.index("mapq255")
        if p.get("unique") and not uq:
            m |= 1 << self.REASONS.index("multimap")
        if p.get("minlen") and alnq < p["minlen"]:
            m |= 1 << self.REASONS.index("short")
        unknown = False
        if p.get("minid", 0) > 0:
            if ident is None:
                unknown = True
                if p.get("noid_drop"):
                    m |= 1 << self.REASONS.index("identity_unknown")
            elif ident < p["minid"] - (1e-6 if from_de else 0):
                m |= 1 << self.REASONS.index("identity")
        noqual = p.get("bq", 0) > 0 and rec_qual(r) is None
        if noqual and (p.get("noqual_drop") or p.get("noseq_drop") and not r.lseq):
            m |= 1 << self.REASONS.index("base_quality_unknown")
        return m, unknown, mq255, noqual

    def contributions(self, tid, start, end, p, multi_rg=False):
        """Per record (index -> (blocks, overlap spans, mate index or None))
        under policy p for the records eligible under p whose counted blocks
        reach [start, end), in file order; the overlap spans are the part
        counted once with the mate (subtracted from the later mate)."""
        out = {}
        if tid not in self.by_ref:
            return out
        lst = self.by_ref[tid]
        pos, rend = self.arr[tid]
        idx = np.nonzero((pos < end) & (rend > start))[0]
        first = p.get("no_overlap") == "first"
        pending = {}
        for i in idx:
            r = lst[i]
            m_ = self.evaluate(tid, i, p)[0]
            if m_:
                continue
            m = counted_blocks(r, p.get("count_del", False), p.get("bq", 0))
            none = not m or m[-1][1] <= start
            if none and not first:
                continue
            ov, mate = [], None
            if p.get("no_overlap") and r.flag & 1 and not r.flag & (0x100 | 0x800):
                key = mate_key(r, multi_rg)
                pe = pending.get(key)
                end_ = r.flag & 0xC0
                if pe is not None and pe[3] != end_ and pe[2] == r.pos and pe[1] == r.next_pos:
                    del pending[key]
                    mate = pe[4]
                    for a0, a1 in pe[0]:
                        for b0, b1 in m:
                            if max(a0, b0) < min(a1, b1):
                                ov.append((max(a0, b0), min(a1, b1)))
                elif not r.flag & 8 and r.next_ref == r.ref and r.pos <= r.next_pos < r.rend:
                    pending[key] = ([(r.pos, r.rend)] if first else m, r.pos, r.next_pos, end_, i)
            if not none:
                out[i] = (m, ov, mate)
        return out


DATASETS = {
    "A": dict(
        refs=[("chrA", 1_000_000), ("chrB", 300_000), ("chrC", 20_000), ("chrD", 5_000), ("chrE:1-2", 50_000)],
        plan=[("pair", 0, 0, 1_000_000, 40000), ("single", 0, 600_000, 600_500, 2500),
              ("long", 0, 100_000, 900_000, 40), ("hugecigar", 0, 200_000, 400_000, 3),
              ("edge", 0, 0, 0, 1), ("pair", 1, 0, 300_000, 10000), ("spliced", 1, 0, 300_000, 800),
              ("edge", 1, 0, 0, 1), ("pair", 3, 0, 5_000, 20), ("pair", 4, 0, 50_000, 2000),
              ("unplaced", -1, 0, 0, 200)],
        seed=1),
    "B": dict(
        refs=[("chrBig", 700_000_000), ("chrSmall", 10_000)],
        plan=[("pair", 0, 950_000, 1_050_000, 3000), ("pair", 0, 300_000_000, 300_100_000, 3000),
              ("pair", 0, 536_800_000, 536_950_000, 6000), ("long", 0, 536_800_000, 536_950_000, 10),
              ("pair", 0, 699_900_000, 700_000_000, 3000), ("edge", 0, 0, 0, 1),
              ("pair", 1, 0, 10_000, 300), ("unplaced", -1, 0, 0, 10)],
        seed=2),
}


def generate(outdir):
    os.makedirs(outdir, exist_ok=True)
    for name, ds in DATASETS.items():
        refs, recs = ds["refs"], simulate(ds["refs"], ds["plan"], ds["seed"])
        if name == "A":
            variants = [("A_bai", 65280, 6, True, "bai"), ("A_csi", 8000, 1, False, "csi"),
                        ("A_noidx", 30000, 0, True, None)]
        else:
            variants = [("B_csi", 65280, 6, True, "csi")]
        for vname, bs, lvl, fh, idx in variants:
            path = os.path.join(outdir, vname + ".bam")
            for ext in (".bai", ".csi"):
                if os.path.exists(path + ext):
                    os.remove(path + ext)
            write_bam(path, refs, recs, bs, lvl, fh, seed=ds["seed"])
            if idx == "bai":
                write_bai(path + ".bai", refs, recs)
            elif idx == "csi":
                if name == "A":
                    write_csi(path + ".csi", refs, recs, 12, 6)
                else:
                    write_csi(path + ".csi", refs, recs, 14, 6)
            print("wrote", path, len(recs), "records", os.path.getsize(path), "bytes")
        with open(os.path.join(outdir, name + ".pkl"), "wb") as f:
            pickle.dump((refs, recs), f, protocol=pickle.HIGHEST_PROTOCOL)


if __name__ == "__main__":
    generate(sys.argv[1] if len(sys.argv) > 1 else "sim")
