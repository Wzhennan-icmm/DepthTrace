#!/usr/bin/env python3
"""Makes the small files in testdata/cram: one set of simulated alignments as
BAM and as CRAM files of every version and with every compression method,
written by samtools, together with what `samtools view` prints for them.
Usage: cram_gen.py SAMTOOLS OUTDIR   (needs samtools 1.22 or later)"""
import gzip, hashlib, lzma, os, random, shutil, struct, subprocess, sys, tempfile, zlib

S, DEST = sys.argv[1], sys.argv[2]
rnd = random.Random(2024)
os.makedirs(DEST, exist_ok=True)
# samtools writes the place of the reference into the files (UR): use one that
# will not exist later, so that the tests cannot find it by accident
TMP = tempfile.TemporaryDirectory()
OUT = TMP.name
LEN = {"chrA": 9000, "chrB": 4001, "chrC": 700, "chrEmpty": 1200}
ref = {}
for c, n in LEN.items():
    s = [rnd.choice("ACGT") for _ in range(n)]
    for _ in range(n // 900):  # soft-masked stretches, runs of N, ambiguity codes
        a = rnd.randrange(n - 60)
        s[a:a + 50] = [x.lower() for x in s[a:a + 50]]
        a = rnd.randrange(n - 60)
        s[a:a + 7] = "N" * 7
        s[rnd.randrange(n)] = rnd.choice("RYKM")
    ref[c] = "".join(s)
with open(OUT + "/ref.fa", "w") as f:
    for c, s in ref.items():
        f.write(">%s\n" % c + "".join(s[i:i + 70] + "\n" for i in range(0, len(s), 70)))
subprocess.run([S, "faidx", OUT + "/ref.fa"], check=True)

COMP = str.maketrans("ACGTN", "TGCAN")
hdr = "@HD\tVN:1.6\tSO:coordinate\n" + "".join("@SQ\tSN:%s\tLN:%d\n" % x for x in LEN.items()) + \
      "@RG\tID:lib1\tSM:SMALL\n@RG\tID:lib2\tSM:SMALL\n"


def align(c, p, n, long=False):
    """An alignment of about n read bases from position p on: SEQ, CIGAR, NM, MD, end."""
    g = ref[c].upper()
    ops, seq, nm, md, run, x = [], "", 0, "", 0, p

    def op(k, o):
        if ops and ops[-1][1] == o:
            ops[-1][0] += k
        else:
            ops.append([k, o])
    if rnd.random() < 0.05:
        op(rnd.randrange(1, 30), "H")
    if rnd.random() < 0.2:
        k = rnd.randrange(1, 25)
        op(k, "S")
        seq += "".join(rnd.choice("ACGT") for _ in range(k))
    while len(seq) < n and x < len(g):
        k = min(rnd.randrange(5, 40 if long else 90), n - len(seq), len(g) - x)
        for i in range(k):
            b = g[x]
            if rnd.random() < 0.01:
                b = rnd.choice([y for y in "ACGTN" if y != g[x]])
            seq += b
            if b != g[x] or b == "N":
                nm += 1
                md += "%d%s" % (run, g[x])
                run = 0
            else:
                run += 1
            x += 1
        op(k, "M")
        u = rnd.random()
        if len(seq) >= n or x + 60 >= len(g):
            break
        if u < 0.25:
            k = rnd.randrange(1, 9)
            op(k, "I")
            seq += "".join(rnd.choice("ACGT") for _ in range(k))
            nm += k
        elif u < 0.5:
            k = rnd.randrange(1, 12)
            op(k, "D")
            nm += k
            md += "%d^%s" % (run, g[x:x + k])
            run = 0
            x += k
        elif u < 0.6:
            k = rnd.randrange(20, 55)
            op(k, "N")
            x += k
    if rnd.random() < 0.15:
        k = rnd.randrange(1, 20)
        op(k, "S")
        seq += "".join(rnd.choice("ACGT") for _ in range(k))
    return seq, "".join("%d%s" % (k, o) for k, o in ops), nm, md + str(run), x


last_q = ""
LEVELS = [2, 9, 14, 20, 25, 30, 35, 40]
NEXT = [[rnd.choice(LEVELS) for _ in range(41)] for _ in range(41)]


def quals(n):
    """Base qualities that follow from the two before, mostly (the quality codec of CRAM 3.1 finds
    that), some the same as those of the read before."""
    global last_q
    if rnd.random() < 0.02:
        return "*"
    if len(last_q) == n and rnd.random() < 0.15:
        return last_q
    q = [rnd.choice(LEVELS), rnd.choice(LEVELS)]
    while len(q) < n:
        q.append(NEXT[q[-2]][q[-1]] if rnd.random() < 0.85 else rnd.choice(LEVELS))
    last_q = "".join(chr(33 + x) for x in q)
    return last_q


def tags(nm, md, i):
    t = ["NM:i:%d" % nm, "MD:Z:%s" % md, "AS:i:%d" % (150 - nm)]
    u = rnd.random()
    if u < 0.5:
        t.append("XS:i:%d" % rnd.choice([0, 0, 19, 150 - nm, -3, 70000]))
    if u < 0.1:
        t += ["XT:A:%s" % rnd.choice("UR"), "NH:i:%d" % rnd.choice([1, 1, 2, 5])]
    if i % 17 == 0:
        t += ["XB:B:c,-1,5,127", "XF:f:%g" % (i / 8), "XH:H:1AE301"]
    if i % 23 == 0:
        t += ["XU:B:S,1,65535", "XG:B:f,0.5,-2.25", "XI:B:i,-70000,8", "de:f:0.0125"]
    if i % 5:
        t.append("RG:Z:lib%d" % (1 + i % 2))
    if i % 29 == 0:  # tags that differ from what the reference gives
        t[0] = "NM:i:%d" % (nm + 1)
    if i % 31 == 0:
        t = t[2:]
    return t


recs = []


def rec(name, flag, c, p, mq, cig, seq, q, tg, mc="*", mp=0, tl=0):
    recs.append([c, p, [name, flag, c, p, mq, cig, mc, mp, tl, seq, q] + tg])


for i in range(420):
    c = rnd.choices(["chrA", "chrB", "chrC"], [12, 5, 1])[0]
    name = "sim:%d:%d:%d" % (1 + i % 3, 1100 + i % 7, rnd.randrange(30000))
    p = rnd.randrange(0, LEN[c] - 200)
    s1, c1, n1, m1, e1 = align(c, p, rnd.choice([100, 100, 75]))
    u = rnd.random()
    if u < 0.15:  # single
        seq = s1 if rnd.random() > 0.05 else "*"
        rec(name, rnd.choice([0, 16, 1024, 512, 256, 2048 + 16]), c, p + 1, rnd.choice([60, 60, 0, 13, 255]), c1, seq,
            quals(len(s1)) if seq != "*" else "*", tags(n1, m1, i))
        continue
    p2 = min(max(p + rnd.randrange(-20, 220), 0), LEN[c] - 120)
    if u < 0.22:  # mate unmapped
        q = "".join(rnd.choice("ACGT") for _ in range(100))
        rec(name, 1 + 8 + 64, c, p + 1, 37, c1, s1, quals(len(s1)), tags(n1, m1, i), "=", p + 1)
        rec(name, 1 + 4 + 128, c, p + 1, 0, "*", q, quals(100), ["RG:Z:lib1"], "=", p + 1)
        continue
    c2x = c
    if u < 0.3:  # mate on another sequence
        c2x = rnd.choice([x for x in ("chrA", "chrB", "chrC") if x != c])
        p2 = rnd.randrange(0, LEN[c2x] - 120)
    s2, c2, n2, m2, e2 = align(c2x, p2, 100)
    q1, q2 = quals(len(s1)), quals(len(s2))
    tl = 0 if c2x != c else (max(e1, e2) - min(p, p2)) * (1 if p <= p2 else -1)
    if u > 0.97:  # a TLEN of its own
        tl += 5
    ok = 2 if c2x == c else 0
    rec(name, 1 + ok + 32 + 64, c, p + 1, 60, c1, s1, q1, tags(n1, m1, i), "=" if c2x == c else c2x, p2 + 1, tl)
    rec(name, 1 + ok + 16 + 128, c2x, p2 + 1, 60, c2, s2, q2, tags(n2, m2, i), "=" if c2x == c else c, p + 1, -tl)
for i in range(6):  # long reads with many operations
    p = rnd.randrange(0, 5000)
    s, cg, n, m, e = align("chrA", p, 3000, True)
    rec("long/%d" % i, 16 * (i % 2), "chrA", p + 1, 60, cg, s, quals(len(s)), tags(n, m, i))
order = list(LEN)
recs.sort(key=lambda r: (order.index(r[0]), r[1]))
for i in range(12):  # unplaced
    q = "".join(rnd.choice("ACGTN") for _ in range(80))
    recs.append(["*", 0, ["none:%d" % (i // 2), 77 if i % 2 == 0 else 141, "*", 0, 0, "*", "*", 0, 0, q, quals(80), "RG:Z:lib2"]])
sam = hdr + "".join("\t".join(map(str, r[2])) + "\n" for r in recs)
env = dict(os.environ, REF_PATH="/nonexistent", REF_CACHE="")
subprocess.run([S, "view", "--no-PG", "-b", "-o", OUT + "/small.bam", "-"], input=sam.encode(), check=True, env=env)
MODES = {
    "v21": "version=2.1", "v30": "version=3.0,seqs_per_slice=300", "v31": "version=3.1,seqs_per_slice=300",
    "archive": "version=3.1,archive,level=9,use_arith=1,use_fqz=1,use_tok=1", "arith": "version=3.1,use_arith=1,use_rans=0",
    "fqz": "version=3.1,archive,use_fqz=1,use_arith=0,use_bzip2=0", "xz": "version=3.0,use_rans=0", "bzip2": "version=3.0,use_bzip2=1,use_rans=0,level=9",
    "noref": "version=3.0,no_ref=1", "embed": "version=3.1,embed_ref=1,seqs_per_slice=200", "lossy": "version=3.0,lossy_names=1",
    "slices": "version=3.0,seqs_per_slice=40,slices_per_container=3", "multi": "version=3.0,multi_seq_per_slice=1,seqs_per_slice=250",
    "stored": "version=3.0,store_md=1,store_nm=1",
}


# --- blocks compressed with xz: samtools chooses that only for larger files

def itf8(b, p):
    x = b[p]
    n = 0 if x < 0x80 else 1 if x < 0xc0 else 2 if x < 0xe0 else 3 if x < 0xf0 else 4
    if n == 4:
        v = (x & 15) << 28 | b[p + 1] << 20 | b[p + 2] << 12 | b[p + 3] << 4 | b[p + 4] & 15
    else:
        v = x & (0xff >> (n + 1))
        for i in range(n):
            v = v << 8 | b[p + 1 + i]
    return v, p + n + 1


def put8(v):
    v &= 0xffffffff
    if v < 0x80:
        return bytes([v])
    if v < 0x4000:
        return bytes([v >> 8 | 0x80, v & 255])
    if v < 0x200000:
        return bytes([v >> 16 | 0xc0, v >> 8 & 255, v & 255])
    if v < 0x10000000:
        return bytes([v >> 24 | 0xe0, v >> 16 & 255, v >> 8 & 255, v & 255])
    return bytes([v >> 28 | 0xf0, v >> 20 & 255, v >> 12 & 255, v >> 4 & 255, v & 15])


def with_xz(src, dst):
    """Copies a CRAM 3 file with raw and gzip blocks and compresses its external blocks with xz."""
    b = open(src, "rb").read()
    out, p, k, checks = bytearray(b[:26]), 26, 0, [lzma.CHECK_CRC32, lzma.CHECK_CRC64, lzma.CHECK_NONE, lzma.CHECK_SHA256]
    while p < len(b):
        length = struct.unpack_from("<i", b, p)[0]
        q = p + 4
        for _ in range(4):
            v, q = itf8(b, q)
        for _ in range(2):  # record counter and bases (LTF8, small here)
            q += 1 + (0 if b[q] < 0x80 else 1 if b[q] < 0xc0 else 2 if b[q] < 0xe0 else 3 if b[q] < 0xf0 else 4)
        fixed = b[p + 4:q]
        nblk, q = itf8(b, q)
        nl, q = itf8(b, q)
        marks = []
        for _ in range(nl):
            v, q = itf8(b, q)
            marks.append(v)
        q += 4
        start, end, body, moved = q, q + length, bytearray(), {}
        while q < end:
            moved[q - start] = len(body)
            h = q
            method, kind = b[q], b[q + 1]
            cid, q = itf8(b, q + 2)
            cs, q = itf8(b, q)
            rs, q = itf8(b, q)
            data = b[q:q + cs]
            q += cs + 4
            if kind == 4 and rs > 0 and method in (0, 1):
                raw = data if method == 0 else gzip.decompress(data)
                data = lzma.compress(raw, format=lzma.FORMAT_XZ, check=checks[k % 4], preset=k % 10)
                k += 1
                n = bytes([3, kind]) + put8(cid) + put8(len(data)) + put8(rs) + data
                body += n + struct.pack("<I", zlib.crc32(n))
            else:
                body += b[h:q]
        n = struct.pack("<i", len(body)) + fixed + put8(nblk) + put8(nl) + b"".join(put8(moved[m]) for m in marks)
        out += n + struct.pack("<I", zlib.crc32(n)) + body
        p = end
    open(dst, "wb").write(out)


# more reads with qualities that need a longer memory, for the quality codec
# (reads equal to the reference, so that the file stays small)
LEVELS = [2, 12, 23, 37]
NEXT = [[rnd.choice(LEVELS) for _ in range(38)] for _ in range(38)]
g = ref["chrA"].upper()
sam = [hdr]
for i, p in enumerate(sorted(rnd.randrange(0, 8800) for _ in range(3500))):
    q = [rnd.choice(LEVELS), rnd.choice(LEVELS)]
    while len(q) < 100:
        q.append(NEXT[q[-2]][q[-1]] if rnd.random() < 0.95 else rnd.choice(LEVELS))
    sam.append("q%d\t%d\tchrA\t%d\t60\t100M\t*\t0\t0\t%s\t%s\n" % (i, 16 * (i & 1), p + 1, g[p:p + 100], "".join(chr(33 + x) for x in q)))
subprocess.run([S, "view", "--no-PG", "-b", "-o", OUT + "/quals.bam", "-"], input="".join(sam).encode(), check=True, env=env)

with open(OUT + "/expected.tsv", "w") as f:
    f.write("#file\trecords\tsha256 of `samtools view -T ref.fa`\n")
    for k, o in MODES.items():
        p = "%s/small.%s.cram" % (OUT, k)
        subprocess.run([S, "view", "--no-PG", "-T", OUT + "/ref.fa", "-O", "cram," + o, "-o", p, OUT + ("/quals.bam" if k == "fqz" else "/small.bam")],
                       check=True, env=env)
        if k == "xz":
            with_xz(p, p + ".xz")
            os.replace(p + ".xz", p)
        t = subprocess.run([S, "view", "-T", OUT + "/ref.fa", p], check=True, env=env, capture_output=True).stdout
        f.write("%s.%s.cram\t%d\t%s\n" % ("quals" if k == "fqz" else "small", k, len(t.splitlines()), hashlib.sha256(t).hexdigest()))
        print(k, os.path.getsize(p), len(t.splitlines()))
# the records as a CRAM file gives them back: NM and MD are there for every read
subprocess.run([S, "view", "--no-PG", "-b", "-T", OUT + "/ref.fa", "-o", OUT + "/restored.bam", OUT + "/small.v30.cram"], check=True, env=env)
os.replace(OUT + "/small.fqz.cram", OUT + "/quals.fqz.cram")
for x in os.listdir(OUT):
    if x != "quals.bam":
        shutil.copy(OUT + "/" + x, DEST)
