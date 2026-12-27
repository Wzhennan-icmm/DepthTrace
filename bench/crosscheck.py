#!/usr/bin/env python3
"""Position-by-position check of depthtrace against other depth tools.

usage: crosscheck.py --bam in.bam --region chr1:1000001-1100000 --policy 'q=20,s'
                     [--depthtrace depthtrace] [--samtools samtools] [--mosdepth mosdepth]
                     [--pandepth pandepth] [--report crosscheck.tsv]

For every tool found, runs the command line that `depthtrace recipe` prints
for the policy, then compares with `depthtrace depth -a` over the region:
positions compared, identical positions, largest absolute difference and
the first differing positions (explain them record by record with
`depthtrace compare` and its evidence). PanDepth reports region statistics,
so its total depth and covered sites are compared instead. The report
records the version and the exact command of every tool; rules the tool
cannot express are listed (differences are then expected, not defects).
"""
import argparse, gzip, os, shutil, subprocess, sys, tempfile

import numpy as np


def sh(cmd, cwd):
    p = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError("%s\n%s" % (cmd, p.stderr[-2000:]))
    return p.stdout


def version(tool, args):
    try:
        p = subprocess.run([tool] + args, capture_output=True, text=True, timeout=30)
        return (p.stdout or p.stderr).strip().splitlines()[0]
    except Exception as e:  # noqa: BLE001
        return "unknown (%s)" % e


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--region", required=True, help="chrom:start-end, 1-based inclusive")
    ap.add_argument("--policy", default="default", help="depthtrace policy: JSON file or inline form")
    ap.add_argument("--depthtrace", "--deptrace", default="depthtrace")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--mosdepth", default="mosdepth")
    ap.add_argument("--pandepth", default="pandepth")
    ap.add_argument("--report", default="crosscheck.tsv")
    a = ap.parse_args()
    bam = os.path.abspath(a.bam)
    region = a.region.replace(",", "")
    chrom, rng = region.rsplit(":", 1)
    s, e = (int(x) for x in rng.split("-"))
    L = e - s + 1
    work = tempfile.mkdtemp(prefix="crosscheck_")
    recipe = sh("%s recipe -A '%s' -i '%s' -R '%s'" % (a.depthtrace, a.policy, bam, region), work)
    cmds = {}
    for line in recipe.splitlines():
        for tool in ("depthtrace depth", "samtools depth", "mosdepth", "pandepth", "printf"):
            if line.startswith(tool):
                cmd, _, note = line.partition("  # 无对应选项:")
                cmds[tool.split()[0]] = (cmd.strip(), note.strip())
    rows = [("tool", "version", "command", "unmatched_rules", "positions", "identical", "identical_pct", "max_abs_diff", "first_differences")]
    # depthtrace: the reference of the comparison
    out = sh(a.depthtrace + cmds["depthtrace"][0][len("depthtrace"):], work)
    ref = np.array([int(l.split("\t")[2]) for l in out.splitlines() if l and not l.startswith("#")], dtype=np.int64)
    assert len(ref) == L, "depthtrace returned %d positions for %d" % (len(ref), L)
    rows.append(("depthtrace", version(a.depthtrace, ["version"]), cmds["depthtrace"][0], "", L, L, "100.000", 0, ""))

    def compare(tool, ver, cmd, note, got):
        d = got - ref
        bad = np.nonzero(d)[0]
        first = ";".join("%s:%d=%d/%d" % (chrom, s + i, got[i], ref[i]) for i in bad[:10])
        rows.append((tool, ver, cmd, note, L, L - len(bad), "%.3f" % (100 * (L - len(bad)) / L),
                     int(np.abs(d).max()) if L else 0, first))
        print("%-9s identical %d / %d (%.3f%%), max |diff| %d%s" % (tool, L - len(bad), L, 100 * (L - len(bad)) / L,
              int(np.abs(d).max()) if L else 0, "  [rules without an option: " + note + "]" if note else ""))

    if shutil.which(a.samtools):
        cmd, note = cmds["samtools"]
        cmd = a.samtools + cmd[len("samtools"):]
        got = np.zeros(L, dtype=np.int64)
        for l in sh(cmd, work).splitlines():
            c, p, v = l.split("\t")[:3]
            if c == chrom and s <= int(p) <= e:
                got[int(p) - s] = int(v)
        compare("samtools", version(a.samtools, ["--version"]), cmd, note, got)
    else:
        print("samtools: not found, skipped")
    if shutil.which(a.mosdepth):
        sh(cmds["printf"][0], work)
        cmd, note = cmds["mosdepth"]
        cmd = a.mosdepth + cmd[len("mosdepth"):]
        sh(cmd, work)
        got = np.zeros(L, dtype=np.int64)
        with gzip.open(os.path.join(work, "out.per-base.bed.gz"), "rt") as f:
            for l in f:
                c, x, y, v = l.rstrip("\n").split("\t")
                x, y = max(int(x), s - 1), min(int(y), e)
                if c == chrom and x < y:
                    got[x - (s - 1):y - (s - 1)] = int(v)
        compare("mosdepth", version(a.mosdepth, ["--version"]), cmd, note, got)
    else:
        print("mosdepth: not found, skipped")
    if shutil.which(a.pandepth):
        sh(cmds["printf"][0], work)
        cmd, note = cmds["pandepth"]
        cmd = a.pandepth + cmd[len("pandepth"):]
        sh(cmd, work)
        stat = [f for f in os.listdir(work) if f.startswith("out.") and "stat" in f]
        total = covered = None
        for fn in stat:
            op = gzip.open if fn.endswith(".gz") else open
            with op(os.path.join(work, fn), "rt") as f:
                for l in f:
                    x = l.rstrip("\n").split("\t")
                    if x[0] == chrom and len(x) >= 6 and x[1].isdigit():
                        covered, total = int(x[-4]), int(x[-3])
        ok = total == int(ref.sum()) and covered == int((ref > 0).sum())
        rows.append(("pandepth", version(a.pandepth, ["-h"]), cmd, note, L, "", "", "",
                     "TotalDepth %s vs %d, CoveredSite %s vs %d (%s)" % (total, ref.sum(), covered, (ref > 0).sum(), "equal" if ok else "DIFFERENT")))
        print("pandepth  total depth %s vs %d, covered %s vs %d" % (total, ref.sum(), covered, (ref > 0).sum()))
    else:
        print("pandepth: not found, skipped")
    with open(a.report, "w") as f:
        f.write("# depthtrace crosscheck: %s %s policy %s\n" % (bam, region, a.policy))
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print("report:", a.report)
    shutil.rmtree(work)


if __name__ == "__main__":
    sys.exit(main())
