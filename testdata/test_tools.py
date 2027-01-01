#!/usr/bin/env python3
"""Depth at every position against the real samtools, mosdepth and PanDepth.

usage: test_tools.py BIN SIMDATA_DIR [--samtools PATH] [--mosdepth PATH] [--pandepth PATH] [--report out.tsv]

The other tests compare depthtrace with an oracle written for this project;
this one compares it with the tools people use, on the simulated set of
simbam.py (short reads with every CIGAR operation, 60 kb reads, spliced
reads, a read with 68,000 operations, unusual pairs, missing qualities) and
on scenario.bam of scenario_gen.py. Tools that are not installed are skipped.

Where the definitions are the same the depth must be equal at every
position. Mate overlap is defined differently on purpose: samtools depth -s
skips the later mate up to the end of the earlier one; depthtrace takes away
only what the earlier mate really counted. The test computes both
definitions from the alignments and checks each program against its own.
"""
import argparse
import gzip
import os
import pickle
import shutil
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import __main__  # noqa: E402
import scenario_gen  # noqa: E402
import simbam  # noqa: E402
from simbam import Oracle, counted_blocks  # noqa: E402

__main__.Rec = simbam.Rec

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("bin")
ap.add_argument("data")
for t in ("samtools", "mosdepth", "pandepth"):
    ap.add_argument("--" + t, default=shutil.which(t))
ap.add_argument("--report")
a = ap.parse_args()
BIN, DATA = os.path.abspath(a.bin), os.path.abspath(a.data)
fails = checks = 0
rows = []


def check(ok, msg, note=""):
    global fails, checks
    checks += 1
    rows.append((("same" if ok else "DIFFERENT"), msg, note))
    print(("ok   " if ok else "FAIL ") + msg + ("  " + note if note else ""), flush=True)
    fails += not ok


def run(cmd, **kw):
    p = subprocess.run([str(x) for x in cmd], capture_output=True, **kw)
    if p.returncode:
        raise RuntimeError("%s\n%s" % (" ".join(map(str, cmd)), p.stderr.decode()[-1500:]))
    return p.stdout


def arrays(refs):
    return {n: np.zeros(l, dtype=np.int64) for n, l in refs}


def ours(bam, refs, opts, out):
    run([BIN, "depth", "-i", bam, "-a", "-plain", "-o", out] + opts)
    return positions(open(out + ".site", "rb"), refs)


def positions(f, refs):
    d = arrays(refs)
    for l in f:
        c, p, v = l.split(b"\t")[:3]
        x = d[c.decode()]
        if int(p) <= len(x):  # samtools also prints positions after the end of the reference (simulated overhangs)
            x[int(p) - 1] = int(v)
    return d


def positions_of(text, L):
    v = np.zeros(L, dtype=np.int64)
    for l in text.decode().splitlines():
        if l and not l.startswith("#"):
            c, p, d = l.split("\t")[:3]
            v[int(p) - 1] = int(d)
    return v


def samtools(bam, refs, opts):
    return positions(run([a.samtools, "depth"] + opts + [bam]).splitlines(), refs)


def mosdepth(bam, refs, opts, out):
    run([a.mosdepth] + opts + [out, bam])
    d = arrays(refs)
    for l in gzip.open(out + ".per-base.bed.gz"):
        c, s, e, v = l.split(b"\t")
        x = d[c.decode()]
        x[int(s):min(int(e), len(x))] = int(v)
    return d


def differ(x, y):
    n = sum(int((x[c] != y[c]).sum()) for c in x)
    return n, sum(len(x[c]) for c in x), max((int(np.abs(x[c] - y[c]).max()) for c in x if len(x[c])), default=0)


def samtools_blocks(r, count_del, bq):
    """The positions samtools depth counts of one record. Two differences from
    depthtrace when -q is used: a deleted base (-J) is counted only when the
    base after it reaches the cutoff, and a record without SEQ counts nothing."""
    if not bq:
        return counted_blocks(r, count_del, 0)
    q = simbam.rec_qual(r) if r.lseq else None
    if q is None and r.lseq:
        return counted_blocks(r, count_del, 0)  # QUAL "*" is 255
    out, x, k = [], r.pos, 0
    for l, op in r.cigar:
        if op in "M=X":
            if r.lseq:
                ok = np.flatnonzero(np.diff(np.concatenate(([0], np.frombuffer(bytes(q[k:k + l]), np.uint8) >= bq, [0])).astype(np.int8)))
                out += [(x + int(s), x + int(e)) for s, e in ok.reshape(-1, 2)]
            x += l
            k += l
        elif op == "D":
            if count_del and (k >= r.lseq or q[k] >= bq):
                out.append((x, x + l))
            x += l
        elif op == "N":
            x += l
        elif op in "IS":
            k += l
    return out


def samtools_depth(o, tid, L, excl=1796, mapq=0, bq=0, count_del=False, once=False):
    """samtools depth, from its documentation and source; with -s the later
    record of a name does not count before the end of the earlier one."""
    out = np.zeros(L + 1, dtype=np.int64)
    seen = {}
    for r in o.by_ref.get(tid, []):
        if r.flag & (excl | 4) or r.mapq < mapq:
            continue
        clip = 0
        if once and r.flag & 1 and not r.flag & 8:
            if r.name in seen:
                clip = seen.pop(r.name)
            elif r.next_pos == -1 or r.next_ref == r.ref and r.next_pos <= r.rend:
                seen[r.name] = r.rend
        for s, e in samtools_blocks(r, count_del, bq):
            s = max(s, clip)
            if s < min(e, L):
                out[s] += 1
                out[min(e, L)] -= 1
    return np.cumsum(out[:-1])


def mosdepth_overlap(o, tid, L, excl, mapq=0):
    """mosdepth without -x: the later mate gives up what both mates count, but
    only in pairs flagged as proper (0x2)."""
    out = np.zeros(L + 1, dtype=np.int64)
    seen = {}

    def add(blocks, v):
        for s, e in blocks:
            if min(e, L) > s:
                out[s] += v
                out[min(e, L)] -= v
    for r in o.by_ref.get(tid, []):
        if r.flag & excl or r.mapq < mapq:
            continue
        add(r.blocks, 1)
        if r.flag & 2 and not r.flag & 0x800:
            if r.next_ref == r.ref and r.rend > r.next_pos and (r.pos < r.next_pos or r.pos == r.next_pos and r.name not in seen):
                seen[r.name] = r
            elif r.name in seen:
                m = seen.pop(r.name)
                add([(max(s, x), min(e, y)) for s, e in m.blocks for x, y in r.blocks if max(s, x) < min(e, y)], -1)
    return np.cumsum(out[:-1])


def main():
    tmp = tempfile.mkdtemp(prefix="tools_")
    os.chdir(tmp)
    scenario_gen.main("scen")
    refs, recs = pickle.load(open(os.path.join(DATA, "A.pkl"), "rb"))[:2]
    o = Oracle(refs, recs)
    A = os.path.join(DATA, "A_bai.bam")
    S = os.path.abspath("scen/scenario.bam")
    sets = [("simulated set", A, refs), ("scenario", S, [("chrS", 120000)])]
    for t in ("samtools", "mosdepth"):
        exe = getattr(a, t)
        print("# %s: %s" % (t, run([exe, "--version"]).decode().splitlines()[0] if exe else "not found, skipped"))
    print("# pandepth: %s" % (a.pandepth or "not found, skipped"))

    if a.samtools:
        same = [([], []), (["-q", 20], ["-Q", 20]), (["-x", 0], ["-g", 1796]), (["-x", 3844], ["-G", 3844]), (["-J"], ["-J"]),
                (["-bq", 20], ["-q", 20]), (["-bq", 35], ["-q", 35]), (["-q", 30, "-P"], ["-Q", 30, "-G", 2304]),
                (["-incl", 2], ["--require-flags", 2]), (["-minlen", 100], ["-l", 100]), (["-minlen", 100, "-x", 0], ["-l", 100, "-g", 1796])]
        # samtools depth -s finds mates by name alone, so that supplementary
        # alignments (0x800) take part: leave them out
        for mine, theirs in (([], []), (["-q", 20], ["-Q", 20]), (["-bq", 35], ["-q", 35]), (["-J"], ["-J"]), (["-q", 10, "-bq", 20, "-minlen", 60], ["-Q", 10, "-q", 20, "-l", 60])):
            same.append((["-s=first", "-P"] + mine, ["-s", "-G", 2304] + theirs))
        for name, bam, rf in sets:
            for mine, theirs in same:
                n, tot, mx = differ(ours(bam, rf, mine, "o"), samtools(bam, rf, ["-aa"] + theirs))
                check(n == 0, "%s: depth %s = samtools depth %s" % (name, " ".join(map(str, mine)) or "(default)", " ".join(map(str, theirs))),
                      "%d positions" % tot if not n else "%d of %d positions differ, max %d" % (n, tot, mx))
        # recipe names the options that give the depth of its samtools command
        for name, bam, rf in sets:
            for pol in ("default", "q=20", "bq=20", "x=0,bq=35", "x=0,bq=35,noqual=noseq", "s,P", "s=first,P", "s,P,bq=35", "s,P,x=1540", "x=1540", "x=772,P", "x=2048,q=5", "J", "J,s,P,q=10", "minlen=60,bq=20,s,P,incl=2"):
                t = run([BIN, "recipe", "-A", pol, "-i", bam, "-R", rf[0][0]]).decode().splitlines()
                k = next(i for i, l in enumerate(t) if l.startswith("samtools depth"))
                theirs = t[k].split("  #")[0].split()[2:-1]
                mine = t[k + 1].split(": ", 1)[1].split() if ": " in t[k + 1] else t[k - 1].split("-stdout")[1].split()
                theirs = ["-aa"] + theirs[theirs.index("-r") + 2:]
                n, tot, mx = differ(ours(bam, rf, mine, "o"), samtools(bam, rf, theirs))
                check(n == 0 and "没有" not in t[k + 1], "%s: recipe %s: depth %s = samtools depth %s" % (name, pol, " ".join(mine) or "(default)", " ".join(theirs)),
                      "%d positions" % tot if not n else "%d of %d positions differ, max %d" % (n, tot, mx))
        for pol, why in (("J,bq=20", "缺失 D"), ("s", "补充比对"), ("u", "唯一比对"), ("minid=0.9", "一致度"), ("bq=20,noqual=drop", "无碱基质量"), ("q=1,mapq255=drop", "MAPQ=255")):
            t = run([BIN, "recipe", "-A", pol]).decode()
            check("没有与这条 samtools 命令逐位点相同的 DepthTrace 规则" in t and why in t.split("相同的 DepthTrace 规则:")[1].splitlines()[0], "recipe %s: no equal rule, says why" % pol)
        # rules defined differently: each program against its own definition
        for mine, theirs, p in ((["-s"], ["-s"], {}), (["-s", "-J"], ["-s", "-J"], dict(count_del=True)), (["-s", "-bq", 35], ["-s", "-q", 35], dict(bq=35)),
                                (["-s", "-q", 20], ["-s", "-Q", 20], dict(mapq=20)), (["-J", "-bq", 35], ["-J", "-q", 35], dict(count_del=True, bq=35)),
                                (["-s", "-J", "-bq", 35], ["-s", "-J", "-q", 35], dict(count_del=True, bq=35)),
                                (["-bq", 35, "-x", 0], ["-q", 35, "-g", 1796], dict(bq=35, excl=0))):
            once = "-s" in mine
            x, y = ours(A, refs, mine, "o"), samtools(A, refs, ["-aa"] + theirs)
            n, tot, mx = differ(x, y)
            low = sum(int((x[c] < y[c]).sum()) for c in x)
            q = dict(dict(excl=1796), **p)
            ok1 = all(np.array_equal(x[c], o.depth(t, 0, L, no_overlap=once, multi_rg=True, **q)) for t, (c, L) in enumerate(refs))
            ok2 = all(np.array_equal(y[c], samtools_depth(o, t, L, once=once, **q)) for t, (c, L) in enumerate(refs))
            check(ok1 and ok2, "simulated set: depth %s, samtools depth %s: %d of %d positions differ, max %d, depthtrace lower at %d" % (
                " ".join(map(str, mine)), " ".join(map(str, theirs)), n, tot, mx, low), "each equals its own definition")
    if a.mosdepth:
        for name, bam, rf in sets:
            for mine, theirs, p in ((["-s"], [], {}), (["-s", "-q", 20], ["-Q", 20], dict(mapq=20)), (["-s", "-x", 3844], ["-F", 3844], dict(excl=3844))):
                x, y = ours(bam, rf, mine, "o"), mosdepth(bam, rf, theirs, "m")
                n, tot, mx = differ(x, y)
                what = "%s: depth %s, mosdepth %s: %d of %d positions differ, max %d" % (name, " ".join(map(str, mine)), " ".join(map(str, theirs)) or "(default)", n, tot, mx)
                if bam == A:
                    p = dict(dict(excl=1796), **p)
                    ok = all(np.array_equal(y[c], mosdepth_overlap(o, t, L, **p)) for t, (c, L) in enumerate(rf))
                    check(ok, what, "mosdepth equals its own definition (proper pairs only)")
                else:
                    check(n == 0, what)
    if a.pandepth:
        def rd(p):
            return [l.rstrip("\n").split("\t") for l in gzip.open(p, "rt") if not l.startswith("#")]
        with open("t.bed", "w") as f:
            f.write("chrS\t1000\t5000\tx\nchrS\t30000\t36000\ty\nchrS\t59000\t63000\tz\n")
        with open("t1.bed", "w") as f:  # PanDepth 2.26 takes the start of a BED line as 1-based
            f.write("chrS\t1001\t5000\tx\nchrS\t30001\t36000\ty\nchrS\t59001\t63000\tz\n")
        with open("g.gff3", "w") as f:
            f.write("".join("chrS\tt\t%s\t%d\t%d\t.\t+\t%s\t%s\n" % x for x in (
                ("mRNA", 25001, 40000, ".", "ID=t1"), ("CDS", 25501, 26000, "0", "ID=c1;Parent=t1"), ("CDS", 31001, 33000, "0", "ID=c2;Parent=t1"),
                ("mRNA", 58001, 64000, ".", "ID=t2"), ("CDS", 58201, 58700, "0", "ID=c3;Parent=t2"), ("CDS", 61001, 63000, "0", "ID=c4;Parent=t2"))))
        for opts, ext in (([], "chr"), (["-w", 1000], "win"), (["-w", 1000, "-q", 20], "win"), (["-x", 0], "chr")):  # every CIGAR operation, long reads
            run([BIN, "depth", "-i", A, "-o", "o"] + opts)
            subprocess.run([a.pandepth, "-i", A, "-o", "p"] + [str(x) for x in opts], capture_output=True)
            x, y = rd("o.%s.stat.gz" % ext), rd("p.%s.stat.gz" % ext)
            check(x == y and x, "simulated set: %s.stat %s = PanDepth" % (ext, " ".join(map(str, opts))), "%d rows, every column" % len(x))
        for opts, ext in (([], "chr"), (["-w", 1000], "win"), (["-b", "t.bed"], "bed"), (["-g", "g.gff3"], "gene"), (["-w", 500, "-q", 20], "win"), (["-w", 1000, "-x", 0], "win")):
            run([BIN, "depth", "-i", S, "-o", "o"] + opts)
            subprocess.run([a.pandepth, "-i", S, "-o", "p"] + ["t1.bed" if x == "t.bed" else str(x) for x in opts], capture_output=True)
            x, y = rd("o.%s.stat.gz" % ext), rd("p.%s.stat.gz" % ext)
            check(x == y and x, "scenario: %s.stat %s = PanDepth" % (ext, " ".join(map(str, opts))), "%d rows, every column" % len(x))
            if x != y:
                print("   ", next((p, q) for p, q in zip(x, y) if p != q))
    if a.samtools:  # the script for one's own data, counting by kind of region; paths with a space
        os.mkdir("own data")
        for x in (S, S + ".bai"):
            shutil.copy(x, "own data")
        bam = os.path.join("own data", os.path.basename(S))
        with open("own data/one.bed", "w") as f:
            f.write("chrS\t1000\t5000\nchrS\t4000\t9000\nother\t0\t900\n")
        with gzip.open("own data/two.bed.gz", "wt") as f:
            f.write("chrS\t8999\t59000\tx\n")
        for pol, L0 in (("q=20", 60000), ("q=30,x=1796,J", 60000)):
            cmd = [sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bench", "crosscheck.py"), "--bam", bam, "--region", "chrS:1-60,000",
                   "--policy", pol, "--strata", "one=own data/one.bed", "--strata", "two=own data/two.bed.gz", "--depthtrace", BIN, "--samtools", a.samtools,
                   "--mosdepth", a.mosdepth or "none", "--pandepth", a.pandepth or "none", "--report", "own.tsv"]
            run(cmd)
            with open("own.tsv") as f:
                t = [l.rstrip("\n").split("\t") for l in f if not l.startswith("#")]
            col = {n: i for i, n in enumerate(t[0])}
            got = {(x[0], x[1]): x for x in t[1:]}
            mask = np.zeros((3, L0), dtype=bool)
            mask[0, 1000:9000] = mask[1, 8999:59000] = True
            mask[2] = ~(mask[0] | mask[1])
            depth = positions_of(run([BIN, "depth", "-i", S, "-R", "chrS:1-%d" % L0, "-a", "-stdout"] + (["-q", "20"] if pol == "q=20" else ["-q", "30", "-J"])), L0)
            want = {"all": (L0, int((depth > 0).sum()))}
            want.update({n: (int(m.sum()), int((depth[m] > 0).sum())) for n, m in zip(("one", "two", "other"), mask)})
            ok = all(int(got["samtools", n][col["positions"]]) == w[0] == int(got["samtools", n][col["identical"]]) and
                     int(got["samtools", n][col["covered"]]) == w[1] for n, w in want.items())
            check(ok, "crosscheck.py %s by kind of region" % pol, ", ".join("%s %d" % (n, w[0]) for n, w in want.items()))
    if a.report:
        with open(a.report, "w") as f:
            f.write("#result\tcomparison\tnote\n" + "".join("\t".join(r) + "\n" for r in rows))
    os.chdir("/")
    shutil.rmtree(tmp)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
