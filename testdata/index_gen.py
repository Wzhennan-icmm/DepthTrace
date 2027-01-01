#!/usr/bin/env python3
"""Makes the files in testdata/cram that test_index.py needs beside those of
cram_gen.py: a CRAM file without reads, one with unaligned reads only, and
spliced reads as BAM and as CRAM with an embedded reference. In the latter,
samtools 1.23 writes slice headers (and an index) that end before the reads:
it derives the reference from MD, which does not show introns.
Usage: index_gen.py SAMTOOLS OUTDIR"""
import os, random, subprocess, sys, tempfile

S, DEST = sys.argv[1], sys.argv[2]
rnd = random.Random(7)
TMP = tempfile.TemporaryDirectory()
OUT = TMP.name
ENV = dict(os.environ, REF_PATH="/nonexistent", REF_CACHE="")


def sam(*a, text=""):
    subprocess.run([S, "view", "--no-PG", *a], input=text.encode(), check=True, env=ENV)


genome = "".join(rnd.choice("ACGT") for _ in range(30000))
with open(OUT + "/ref.fa", "w") as f:
    f.write(">g\n" + "\n".join(genome[i:i + 70] for i in range(0, len(genome), 70)) + "\n")
hdr = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:g\tLN:%d\n" % len(genome)
sam("-T", OUT + "/ref.fa", "-O", "cram,version=3.0", "-o", DEST + "/none.cram", "-", text=hdr)
sam("-T", OUT + "/ref.fa", "-O", "cram,version=3.1", "-o", DEST + "/unaligned.cram", "-", text=hdr + "".join("u%d\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n" % (i, genome[i * 50:i * 50 + 40], "I" * 40) for i in range(5)))
rows = []
for i in range(400):
    a, b = rnd.randrange(20, 80), 0
    b = 100 - a
    p = rnd.randrange(0, 20000)
    gap = rnd.randrange(200, 9000) if rnd.random() < 0.3 else 0
    seq = genome[p:p + a] + genome[p + a + gap:p + a + gap + b]
    rows.append((p, "r%d\t0\tg\t%d\t60\t%s\t*\t0\t0\t%s\t%s\tMD:Z:100\tNM:i:0\n" % (i, p + 1, "%dM%dN%dM" % (a, gap, b) if gap else "100M", seq, "I" * 100)))
rows.sort(key=lambda x: x[0])
sam("-b", "-o", DEST + "/spliced.bam", "-", text=hdr + "".join(r for _, r in rows))
sam("-O", "cram,version=3.0,embed_ref=2,seqs_per_slice=25", "-o", DEST + "/spliced.cram", DEST + "/spliced.bam")
subprocess.run([S, "index", DEST + "/spliced.cram"], check=True)
