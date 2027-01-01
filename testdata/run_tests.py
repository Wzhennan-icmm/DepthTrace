#!/usr/bin/env python3
"""Compare depthtrace CLI output against the independent oracle in simbam.py."""
import os
import pickle
import random
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402,F401  (needed to unpickle Rec)
from simbam import Oracle  # noqa: E402
import __main__  # noqa: E402
__main__.Rec = simbam.Rec  # records were pickled by simbam run as a script

BIN, DATA = sys.argv[1], sys.argv[2]
QUICK = "--quick" in sys.argv

FILTERS = [
    ([], dict()),
    (["-q", "20"], dict(mapq=20)),
    (["-x", "0"], dict(excl=0)),
    (["-x", "3844"], dict(excl=3844)),
    (["-J"], dict(count_del=True)),
    (["-s"], dict(no_overlap=True)),
    (["-J", "-s", "-q", "10", "-incl", "2"], dict(count_del=True, no_overlap=True, mapq=10, incl=2)),
    (["-s=first"], dict(no_overlap="first")),
    (["-s=first", "-q", "5", "-bq", "33"], dict(no_overlap="first", mapq=5, bq=33)),
    (["-x", "0", "-bq", "33"], dict(excl=0, bq=33)),  # secondary alignments come without SEQ and QUAL
    (["-x", "0", "-bq", "33", "-noqual", "noseq"], dict(excl=0, bq=33, noseq_drop=True)),
    (["-x", "0", "-bq", "33", "-noqual", "drop"], dict(excl=0, bq=33, noqual_drop=True)),
    # alignment-quality filters
    (["-u"], dict(unique=True)),
    (["-P"], dict(primary=True)),
    (["-unique", "-primary", "-s"], dict(unique=True, primary=True, no_overlap=True)),
    (["-minid", "0.9"], dict(minid=0.9)),
    (["-minid", "97.5", "-minlen", "120", "-J"], dict(minid=0.975, minlen=120, count_del=True)),
    (["-minlen", "1000", "-x", "0", "-u"], dict(minlen=1000, excl=0, unique=True)),
]

fails = 0
checks = 0


def run(args):
    p = subprocess.run([BIN, "depth"] + args + ["--stdout", "-t", "3"], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(" ".join(args) + "\n" + p.stderr)
    return p.stdout


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("FAIL:", msg)


def site_test(f, refs, orc, tid, s, e, fa, fo):
    name = refs[tid][0]
    out = run(["-i", f, "-R", "%s:%d-%d" % (name, s + 1, e), "-a"] + fa)
    got = np.array([int(l.rsplit("\t", 1)[1]) for l in out.splitlines() if l], dtype=np.int64)
    exp = orc.depth(tid, s, e, **fo)
    if len(got) != len(exp) or not np.array_equal(got, exp):
        bad = np.nonzero(got != exp)[0] if len(got) == len(exp) else []
        msg = "sites %s %s:%d-%d %s len %d/%d" % (os.path.basename(f), name, s + 1, e, fa, len(got), len(exp))
        if len(bad):
            i = bad[0]
            msg += " first diff @%d got %d exp %d (n=%d)" % (s + i + 1, got[i], exp[i], len(bad))
        check(False, msg)
    else:
        check(True, "")


def win_expect(name, d, s, e, w):
    lines = []
    x = s
    while x < e:
        be = min((x // w + 1) * w, e)
        seg = d[x - s:be - s]
        L = be - x
        cov = int(np.count_nonzero(seg))
        tot = int(seg.sum())
        lines.append("%s\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f" % (name, x + 1, be, L, cov, tot, 100 * cov / L, tot / L))
        x = be
    return lines


def win_test(f, refs, orc, tid, s, e, w, fa, fo):
    name = refs[tid][0]
    out = run(["-i", f, "-R", "%s:%d-%d" % (name, s + 1, e), "-w", str(w)] + fa)
    got = [l for l in out.splitlines() if l and not l.startswith("#")]
    exp = win_expect(name, orc.depth(tid, s, e, **fo), s, e, w)
    if got != exp:
        diff = next((i for i in range(min(len(got), len(exp))) if got[i] != exp[i]), None)
        check(False, "windows %s %s:%d-%d w=%d %s: %d/%d lines, first diff %s" % (
            os.path.basename(f), name, s + 1, e, w, fa, len(got), len(exp),
            None if diff is None else (got[diff], exp[diff])))
    else:
        check(True, "")


def slide_expect(name, d, s, e, w, st, detail=False):
    """bedtools makewindows -g -w w -s st, clipped to [s, e): windows k*st .. k*st+w."""
    lines = []
    k = max(0, (s - w) // st)
    while k * st < e:
        a, b = max(k * st, s), min(k * st + w, e)
        if a < b:
            seg = d[a - s:b - s]
            L = b - a
            cov, tot = int(np.count_nonzero(seg)), int(seg.sum())
            line = "%s\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f" % (name, a + 1, b, L, cov, tot, 100 * cov / L, tot / L)
            if detail:
                line += "\t%d\t%d" % (seg.min(), seg.max())
            lines.append(line)
        k += 1
    return lines


def slide_test(f, refs, orc, tid, s, e, w, st, fa, fo, detail=False):
    name = refs[tid][0]
    out = run(["-i", f, "-R", "%s:%d-%d" % (name, s + 1, e), "-w", str(w), "-step", str(st)] +
              (["-fmt", "detail"] if detail else []) + fa)
    got = [l for l in out.splitlines() if l and not l.startswith("#")]
    exp = slide_expect(name, orc.depth(tid, s, e, **fo), s, e, w, st, detail)
    if got != exp:
        diff = next((i for i in range(min(len(got), len(exp))) if got[i] != exp[i]), None)
        check(False, "sliding %s %s:%d-%d w=%d step=%d %s: %d/%d lines, first diff %s" % (
            os.path.basename(f), name, s + 1, e, w, st, fa, len(got), len(exp),
            None if diff is None else (got[diff], exp[diff])))
    else:
        check(True, "")


def regions_for(refs, ds, rng, n):
    out = []
    if ds == "A":
        out += [(0, 0, 1000), (0, 999_000, 1_000_000), (0, 599_900, 600_700), (0, 0, 1),
                (0, 999_999, 1_000_000), (0, 16383, 16385), (0, 131000, 132000),
                (1, 0, 300_000), (2, 0, 20_000), (3, 0, 5_000), (4, 100, 49_000)]
        for _ in range(n):
            tid = rng.choice([0, 0, 0, 1, 1, 4])
            L = refs[tid][1]
            ln = rng.choice([1, 10, 500, 5000, 40000, 150000, 400000])
            s = rng.randint(0, max(0, L - ln))
            out.append((tid, s, min(L, s + ln)))
    else:
        out += [(0, 950_000, 1_050_000), (0, 300_000_000, 300_100_000), (0, 536_850_000, 536_900_000),
                (0, 536_870_800, 536_871_000), (0, 699_990_000, 700_000_000), (0, 0, 2000),
                (0, 400_000_000, 400_010_000), (1, 0, 10_000)]
        for _ in range(n):
            c = rng.choice([1_000_000, 300_050_000, 536_870_912, 699_950_000])
            s = c + rng.randint(-60000, 40000)
            out.append((0, s, s + rng.choice([1, 300, 20000])))
    return out


def main():
    rng = random.Random(123)
    with open(os.path.join(DATA, "A.pkl"), "rb") as fh:
        refsA, recsA = pickle.load(fh)
    with open(os.path.join(DATA, "B.pkl"), "rb") as fh:
        refsB, recsB = pickle.load(fh)
    orcA, orcB = Oracle(refsA, recsA), Oracle(refsB, recsB)

    # a fresh copy without index: depthtrace must build (and save) one
    for ext in (".bai", ".csi"):
        p = os.path.join(DATA, "A_noidx.bam" + ext)
        if os.path.exists(p):
            os.remove(p)
    # CSI written by depthtrace's own indexer
    csi_copy = os.path.join(DATA, "A_gocsi.bam")
    shutil.copy(os.path.join(DATA, "A_noidx.bam"), csi_copy)
    subprocess.run([BIN, "index", "-c", csi_copy], check=True, capture_output=True)

    files = [("A", os.path.join(DATA, n + ".bam"), refsA, orcA) for n in ("A_bai", "A_csi", "A_noidx", "A_gocsi")]
    files.append(("B", os.path.join(DATA, "B_csi.bam"), refsB, orcB))
    nreg = 6 if QUICK else 14
    for ds, f, refs, orc in files:
        regs = regions_for(refs, ds, rng, nreg)
        for fa, fo in FILTERS:
            for tid, s, e in regs:
                site_test(f, refs, orc, tid, s, e, fa, fo)
            for tid, s, e in regs[:6]:
                for w in (1, 7, 1000, 16384, 100000):
                    if w == 1 and e - s > 50000:
                        continue
                    win_test(f, refs, orc, tid, s, e, w, fa, fo)
            if fa in (FILTERS[0][0], FILTERS[3][0], FILTERS[7][0]):  # sliding windows (-step)
                for tid, s, e in regs[:5]:
                    for w, st in ((1000, 500), (1000, 300), (7, 3), (100000, 30000), (500, 1200), (100, 1), (2, 1)):
                        if st == 1 and e - s > 50000:
                            continue
                        slide_test(f, refs, orc, tid, s, e, w, st, fa, fo, detail=(w, st) in ((1000, 300), (100, 1)))
        print("%-12s %d checks so far, %d failures" % (os.path.basename(f), checks, fails))

    # whole-genome chromosome statistics and windows
    for fa, fo in FILTERS[:4] + FILTERS[5:6] + FILTERS[9:11]:
        out = run(["-i", files[0][1]] + fa)
        got = [l for l in out.splitlines() if l and not l.startswith("#")]
        exp = []
        for tid, (name, L) in enumerate(refsA):
            d = orcA.depth(tid, 0, L, **fo)
            cov, tot = int(np.count_nonzero(d)), int(d.sum())
            exp.append("%s\t%d\t%d\t%d\t%.2f\t%.2f" % (name, L, cov, tot, 100 * cov / L, tot / L))
        check(got == exp, "chr.stat %s\n%s\n%s" % (fa, got, exp))
        out = run(["-i", files[1][1], "-w", "50000"] + fa)
        got = [l for l in out.splitlines() if l and not l.startswith("#")]
        exp = []
        for tid, (name, L) in enumerate(refsA):
            exp += win_expect(name, orcA.depth(tid, 0, L, **fo), 0, L, 50000)
        check(got == exp, "genome windows %s" % fa)
        out = run(["-i", files[2][1], "-w", "50000", "-step", "20000", "-fmt", "detail"] + fa)
        got = [l for l in out.splitlines() if l and not l.startswith("#")]
        exp = []
        for tid, (name, L) in enumerate(refsA):
            exp += slide_expect(name, orcA.depth(tid, 0, L, **fo), 0, L, 50000, 20000, True)
        check(got == exp, "genome sliding windows %s (%d/%d lines)" % (fa, len(got), len(exp)))
        out = run(["-i", files[0][1], "-w", "1000", "-step", "1000"] + fa)  # step = window: plain windows
        check(out == run(["-i", files[0][1], "-w", "1000"] + fa), "-step equal to -w %s" % fa)

    # BED statistics (overlapping regions, named and unnamed)
    bed = os.path.join(DATA, "t.bed")
    rows = []
    for _ in range(60):
        tid = rng.choice([0, 0, 1, 2, 4])
        L = refsA[tid][1]
        s = rng.randint(0, L - 2)
        e = min(L, s + rng.randint(1, 30000))
        rows.append((tid, s, e, rng.choice(["", "gene%d" % rng.randint(1, 99)])))
    with open(bed, "w") as fh:
        fh.write("track name=test\n")
        for tid, s, e, nm in rows:
            fh.write("%s\t%d\t%d%s\n" % (refsA[tid][0], s, e, ("\t" + nm) if nm else ""))
    for fa, fo in FILTERS[:2] + FILTERS[5:6] + FILTERS[11:12]:
        out = run(["-i", files[0][1], "-b", bed] + fa)
        got = [l for l in out.splitlines() if l and not l.startswith("#")]
        exp = []
        for tid, s, e, nm in rows:
            name = refsA[tid][0]
            d = orcA.depth(tid, s, e, **fo)
            cov, tot, L = int(np.count_nonzero(d)), int(d.sum()), e - s
            rid = nm or "%s_%d_%d" % (name, s + 1, e)
            exp.append("%s\t%d\t%d\t%s\t%d\t%d\t%d\t%.2f\t%.2f" % (name, s + 1, e, rid, L, cov, tot, 100 * cov / L, tot / L))
        check(got == exp, "bed.stat %s" % fa)

    # results do not depend on the number of threads (-t / -threads)
    A, Bf = files[0][1], files[4][1]
    nameB = refsB[0][0]
    for args in (["-i", A, "-w", "1000"], ["-i", A, "-w", "10000", "-step", "3000", "-fmt", "detail", "-s", "-J"],
                 ["-i", A, "-a", "-R", "chrA:1-300000,chrB:5000-90000", "-u"], ["-i", A, "-b", bed, "-P"],
                 ["-i", Bf, "-R", "%s:536,000,001-537,500,000" % nameB, "-w", "777", "-step", "500"], ["-i", A]):
        outs = []
        for t in ("1", "2", "5", "8", "0"):
            p = subprocess.run([BIN, "depth"] + args + ["--stdout", "-threads" if t == "5" else "-t", t], capture_output=True, text=True)
            outs.append((p.returncode, p.stdout))
        check(outs[0][0] == 0 and len(outs[0][1]) > 0 and all(o == outs[0] for o in outs), "threads change output %s" % args)
    for t in ("-1", "-30"):
        p = subprocess.run([BIN, "depth", "-i", A, "--stdout", "-t", t], capture_output=True, text=True)
        check(p.returncode == 2 and "线程" in p.stderr, "negative -t %s rejected" % t)
    # invalid -step use is rejected
    for args in (["-step", "100"], ["-w", "100", "-step", "-5"], ["-w", "1000", "-step", "500", "-fmt", "bedgraph"],
                 ["-w", "10000000", "-step", "10"]):
        p = subprocess.run([BIN, "depth", "-i", files[0][1], "--stdout"] + args, capture_output=True, text=True)
        check(p.returncode == 2 and "错误" in p.stderr, "rejected %s" % args)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
