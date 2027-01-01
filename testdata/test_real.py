#!/usr/bin/env python3
"""Real alignments: depthtrace against samtools, mosdepth and PanDepth.

usage: test_real.py BIN DIR [--samtools PATH] [--mosdepth PATH] [--pandepth PATH] [--report out.tsv]

For every coordinate-sorted BAM in DIR (testdata/fetch_real.sh fetches a set
of public short-read, long-read and RNA alignments from nf-core/test-datasets):
  depth        every covered position under eight rules = samtools depth
  -s           on the proper pairs of the file = mosdepth
  statistics   chromosome and window tables = PanDepth, every column (references up to 400 Mb)
  index        our index and that of samtools give the same regional depth
  compare      A and B sums = two samtools depth runs; the parts add up to the
               difference; the evidence adds up; threshold intervals = the
               state of every base; replay reproduces everything
  scan         every rule = its own depth run
"""
import argparse
import collections
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("bin")
ap.add_argument("dir")
for t in ("samtools", "mosdepth", "pandepth"):
    ap.add_argument("--" + t, default=shutil.which(t))
ap.add_argument("--report")
a = ap.parse_args()
BIN = os.path.abspath(a.bin)
if not a.samtools:
    sys.exit("samtools is needed")
fails = checks = 0
table = []


def check(ok, msg):
    global fails, checks
    checks += 1
    fails += not ok
    if not ok:
        print("FAIL " + msg, flush=True)
    return ok


def run(cmd, ok=(0,), text=True):
    p = subprocess.run([str(x) for x in cmd], capture_output=True, text=text)
    if p.returncode not in ok:
        raise RuntimeError("%s\nexit %d\n%s" % (" ".join(map(str, cmd)), p.returncode, (p.stderr if text else p.stderr.decode())[-1500:]))
    return p.stdout


def cover(text):
    """{(chrom, pos): depth} of the positions with depth > 0."""
    d = {}
    for l in text.splitlines():
        c, p, v = l.split("\t")[:3]
        if v != "0":
            d[c, int(p)] = int(v)
    return d


RULES = [([], []), (["-q", 20], ["-Q", 20]), (["-x", 0], ["-g", 1796]), (["-x", 3844], ["-G", 3844]), (["-J"], ["-J"]),
         (["-bq", 20], ["-q", 20]), (["-P", "-q", 1], ["-G", 2304, "-Q", 1]), (["-minlen", 50], ["-l", 50]),
         # finds mates by name alone: without supplementary alignments
         (["-s=first", "-P"], ["-s", "-G", 2304]), (["-s=first", "-P", "-q", 20], ["-s", "-G", 2304, "-Q", 20])]


def tsv(path):
    head, rows = None, []
    op = gzip.open if path.endswith(".gz") else open
    for l in op(path, "rt", encoding="utf-8"):
        l = l.rstrip("\n")
        if l.startswith("track") or l.startswith("# "):
            continue
        if l.startswith("#"):
            head = l[1:].split("\t")
        else:
            rows.append(dict(zip(head, l.split("\t"))))
    return rows


def templates(bam, chrom, pos):
    """Distinct read names with a base (M, =, X) on a position."""
    out = set()
    for l in run([a.samtools, "view", "-F", 1796, bam, "%s:%d-%d" % (chrom, pos, pos)]).splitlines():
        f = l.split("\t")
        x = int(f[3])
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
            if op in "M=X" and x <= pos < x + int(n):
                out.add(f[0])
            if op in "M=XDN":
                x += int(n)
    return len(out)


def one(bam, tmp):
    name = os.path.basename(bam)
    os.chdir(tmp)
    for f in os.listdir("."):
        shutil.rmtree(f) if os.path.isdir(f) else os.remove(f)
    os.symlink(bam, "x.bam")
    head = run([a.samtools, "view", "-H", "x.bam"])
    refs = {l.split("\t")[1][3:]: int(next(x for x in l.split("\t") if x.startswith("LN:"))[3:]) for l in head.splitlines() if l.startswith("@SQ")}
    mapped = int(run([a.samtools, "view", "-c", "-F", 4, "x.bam"]))
    if not refs or not mapped:
        p = subprocess.run([BIN, "depth", "-i", "x.bam", "-o", "o"], capture_output=True, text=True)
        print("     %-60s no alignments: depthtrace exits with %d: %s" % (name, p.returncode, (p.stderr.strip().splitlines() or [""])[-1]))
        return
    run([BIN, "index", "x.bam"])
    # depth
    npos, first = 0, None
    for mine, theirs in RULES:
        x = cover(run([BIN, "depth", "-i", "x.bam", "-S", "-stdout"] + mine))
        y = cover(run([a.samtools, "depth"] + theirs + ["x.bam"]))
        if first is None:
            first, npos = x, len(x)
        if x != y and "-bq" in mine:  # records without SEQ: samtools counts none of their bases
            y2 = cover(run([a.samtools, "depth"] + theirs + ["-e", 'length(seq)>0', "x.bam"], ok=(0, 1)) or "") or y
            print("     %s: %d positions differ under -bq" % (name, sum(x.get(k) != y.get(k) for k in x.keys() | y.keys())))
        if x != y and "-s=first" in mine:
            # samtools finds mates by name in the whole file: a name that two
            # pairs share leads it astray. In a region around the pair it does not.
            bad = sorted(k for k in x.keys() | y.keys() if x.get(k) != y.get(k))
            near = set()
            for c, p in bad:
                if (c, p) not in near:
                    y2 = cover(run([a.samtools, "depth"] + theirs + ["-r", "%s:%d-%d" % (c, max(p - 2000, 1), p + 4000), "x.bam"]))
                    for q in range(p, p + 2000):
                        near.add((c, q))
                        if x.get((c, q)) == y2.get((c, q)):
                            y[c, q] = x.get((c, q))
                            if y[c, q] is None:
                                del y[c, q]
            print("     %s: %d positions differ under -s=first in the whole file, %d in the region alone" % (name, len(bad), sum(x.get(k) != y.get(k) for k in bad)))
        check(x == y, "%s: depth %s = samtools depth %s (%d positions differ)" % (name, mine, theirs, sum(x.get(k) != y.get(k) for k in x.keys() | y.keys())))
    # the regions that are covered: at most 40 stretches
    by = collections.defaultdict(list)
    for c, p in first:
        by[c].append(p)
    regs = []
    for c, ps in by.items():
        ps.sort()
        s = e = ps[0]
        for p in ps[1:]:
            if p - e > 5000:
                regs.append((c, s, e))
                s = p
            e = p
        regs.append((c, s, e))
    regs = sorted(sorted(regs, key=lambda r: r[1] - r[2])[:40])
    regs = [(c, max(1, s - 100), min(refs[c], e + 100)) for c, s, e in regs]
    # index of samtools
    os.rename("x.bam.bai" if os.path.exists("x.bam.bai") else "x.bam.csi", "ours.idx")
    R = [w for c, s, e in regs for w in ("-R", "%s:%d-%d" % (c, s, e))]
    run([a.samtools, "index", "x.bam"])
    y = run([BIN, "depth", "-i", "x.bam", "-a", "-stdout"] + R)
    os.remove("x.bam.bai")
    run([BIN, "index", "x.bam"])
    check(run([BIN, "depth", "-i", "x.bam", "-a", "-stdout"] + R) == y, name + ": same regional depth with either index")
    # pairs
    pairs = int(run([a.samtools, "view", "-c", "-f", 2, "-F", 3852, "x.bam"]))
    if a.mosdepth:
        run([a.samtools, "view", "-b", "-o", "p.bam"] + (["-f", 2, "-F", 2048] if pairs else ["-F", 1]) + ["x.bam"])
        run([a.samtools, "index", "p.bam"])
        run([a.mosdepth, "m", "p.bam"])
        y = {}
        for l in gzip.open("m.per-base.bed.gz", "rt"):
            c, s, e, v = l.rstrip("\n").split("\t")
            if v != "0":
                for p in range(int(s) + 1, int(e) + 1):
                    y[c, p] = int(v)
        x = cover(run([BIN, "depth", "-i", "p.bam", "-S", "-stdout", "-s"]))
        diff = sorted(k for k in x.keys() | y.keys() if x.get(k, 0) != y.get(k, 0))
        if 0 < len(diff) <= 500:
            # mosdepth 0.3.15 loses a base where two mates start at the same position and the one met first is longer:
            # count the templates that cover the position, straight from the alignments
            print("     %s: %d positions differ from mosdepth, e.g. %s:%d (%d, mosdepth %d)" % (name, len(diff), diff[0][0], diff[0][1], x.get(diff[0], 0), y.get(diff[0], 0)))
            check(all(templates("p.bam", c, p) == x.get((c, p), 0) for c, p in diff), name + ": depth -s = number of templates that cover the position")
        else:
            check(not diff, "%s: depth -s = mosdepth on %s (%d positions differ)" % (name, "proper pairs" if pairs else "single reads", len(diff)))
    if a.pandepth and sum(refs.values()) < 4e8:  # it takes minutes per file on GRCh38 with its 3,366 sequences
        rd = lambda p: [l.rstrip("\n").split("\t") for l in gzip.open(p, "rt") if not l.startswith("#")]
        for opts, ext in (([], "chr"), (["-w", 1000], "win"), (["-w", 200, "-q", 20], "win")):
            run([BIN, "depth", "-i", "x.bam", "-o", "o"] + opts)
            subprocess.run([a.pandepth, "-i", "x.bam", "-o", "p"] + [str(x) for x in opts], capture_output=True)
            x, y = rd("o.%s.stat.gz" % ext), rd("p.%s.stat.gz" % ext)
            if ext == "win":  # PanDepth 2.26 leaves out a last window of one base
                x = [r for r in x if r[3] != "1"]
                y = [r for r in y if r[3] != "1"]
            check(sorted(x) == sorted(y), "%s: %s.stat = PanDepth" % (name, ext))
    # two rules
    A, B = ["-q", 0], ["-Q", 0]
    rule = "q=30,P" + (",s" if pairs else ",minlen=500")
    with open("r.bed", "w") as f:
        f.writelines("%s\t%d\t%d\tr%d\n" % (c, s - 1, e, i) for i, (c, s, e) in enumerate(regs))
    run([BIN, "compare", "-i", "x.bam", "-b", "r.bed", "-A", "default", "-B", rule, "-T", "10,20", "-evidence", "-tracks", "all", "-gz", "no", "-identity", "records", "-o", "cmp"])
    dA = cover(run([BIN, "depth", "-i", "x.bam", "-S", "-stdout"]))
    dB = cover(run([BIN, "depth", "-i", "x.bam", "-S", "-stdout", "-q", 30, "-P"] + (["-s"] if pairs else ["-minlen", 500])))
    inside = {}
    for c, s, e in regs:
        inside.setdefault(c, []).append((s, e))
    ok = lambda k: any(s <= k[1] <= e for s, e in inside.get(k[0], ()))
    sA, sB = sum(v for k, v in dA.items() if ok(k)), sum(v for k, v in dB.items() if ok(k))
    s = json.load(open("cmp/manifest.json"))["summary"]
    check((s["A_sum"], s["B_sum"]) == (sA, sB), name + ": compare sums = depth sums")
    check(s["A_sum"] - s["B_sum"] == s["A_only_bases"] - s["B_only_bases"] + s["counting_bases"] == s["by_union"]["plus"] - s["by_union"]["minus"], name + ": the parts add up")
    ev = tsv("cmp/evidence.tsv")
    check(sum(int(r["delta"]) for r in ev) == sA - sB and len(ev) == s["evidence_records"], name + ": the evidence adds up")
    lost = sum(1 for k, v in dA.items() if ok(k) and v >= 20 and dB.get(k, 0) < 20)
    fl = tsv("cmp/threshold_20.bed")
    check(sum(int(r["end"]) - int(r["start"]) for r in fl if r["state"] == "newly_below") == lost == s["lost_20"], name + ": threshold intervals = the state of every base")
    run([BIN, "replay", "-manifest", "cmp/manifest.json"])
    check(True, name + ": replay")
    run([BIN, "figure", "-manifest", "cmp/manifest.json", "-max", 2, "-o", "figs"])
    # scan
    run([BIN, "scan", "-i", "x.bam", "-b", "r.bed", "-P", "default", "-vary", "q=20,30", "-vary", "J", "-vary", "P", "-T", 10, "-o", "scan"])
    got = {}
    for r in tsv("scan/interval_rules.tsv"):
        got[r["rule"]] = got.get(r["rule"], 0) + int(r["sum"])
    for n, o in (("default", []), ("q=20", ["-Q", 20]), ("q=30", ["-Q", 30]), ("J", ["-J"]), ("P", ["-G", 2304])):
        y = cover(run([a.samtools, "depth"] + o + ["x.bam"]))
        check(got[n] == sum(v for k, v in y.items() if ok(k)), "%s: scan rule %s = samtools depth" % (name, n))
    pg = sorted({x[3:] for l in head.splitlines() if l.startswith("@PG") for x in l.split("\t") if x.startswith("PN:")} & {
        "bwa", "BWA", "bwa-mem2", "minimap2", "pbmm2", "STAR", "Isaac", "dorado", "bowtie2", "hisat2"})
    table.append((name, mapped, ",".join(pg) or "-", len(refs), npos, max(first.values()), s["A_sum"], s["B_sum"], s["evidence_records"], s["lost_20"]))
    print("ok   %-60s %7d alignments, %8d covered positions, max depth %6d, evidence %6d" % (name, mapped, npos, max(first.values()), len(ev)), flush=True)


def main():
    print("# samtools %s; mosdepth %s; PanDepth %s" % (run([a.samtools, "--version"]).split()[1], a.mosdepth and run([a.mosdepth, "--version"]).split()[-1], a.pandepth))
    tmp = tempfile.mkdtemp(prefix="real_")
    for bam in sorted(glob.glob(os.path.join(os.path.abspath(a.dir), "*.bam"))):
        try:
            one(bam, tmp)
        except Exception as e:  # noqa: BLE001
            check(False, "%s: %s" % (os.path.basename(bam), str(e)[:1200]))
    os.chdir("/")
    shutil.rmtree(tmp)
    if a.report:
        with open(a.report, "w") as f:
            f.write("#file\talignments\taligner\treferences\tcovered_positions\tmax_depth\tA_sum\tB_sum\tevidence_records\tlost_20\n")
            f.writelines("\t".join(map(str, r)) + "\n" for r in table)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
