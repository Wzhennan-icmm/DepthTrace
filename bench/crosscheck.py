#!/usr/bin/env python3
"""Position-by-position check of depthtrace against other depth tools, on your own data.

usage: crosscheck.py --bam in.bam|in.cram --region chr1:1000001-1100000 --policy 'q=20,s'
                     [--fasta ref.fa] [--strata easy=easy.bed --strata lowmap=lowmap.bed ...]
                     [--depthtrace depthtrace] [--samtools samtools] [--mosdepth mosdepth]
                     [--pandepth pandepth] [--report crosscheck.tsv]

For every tool found, runs the command line that `depthtrace recipe` prints
for the policy, then compares with `depthtrace depth -a` over the region:
positions compared, identical positions, largest absolute difference and
the first differing positions (explain them record by record with
`depthtrace compare` and its evidence). PanDepth reports region statistics,
so its total depth and covered sites are compared instead. The report
records the version and the exact command of every tool, its wall time,
peak memory and output size; rules the tool cannot express are listed
(differences are then expected, not defects).

--strata NAME=FILE.bed (several times) counts the same positions separately
for each kind of region, for instance ordinary, repeat and low-mappability
regions (GIAB publishes such BED files for GRCh37, GRCh38 and CHM13);
positions in none of the files are reported as "other". Files may overlap.
Use the reference build of the alignment. --fasta is needed for CRAM input
by mosdepth, and by every tool for rules that look at the sequence.

Needs Python 3.9 and numpy; Linux or macOS.
"""
import argparse, gzip, os, shutil, subprocess, sys, tempfile

import numpy as np


# Started by a small process of its own: the peak memory the system reports for
# a program includes that of the process it was started from.
STARTER = """import os, sys, time
t = time.monotonic()
pid = os.fork()
if not pid:
    os.execv("/bin/sh", ["sh", "-c", sys.argv[1]])
_, status, use = os.wait4(pid, 0)
with open(sys.argv[2], "w") as f:
    f.write("%f %d" % (time.monotonic() - t, use.ru_maxrss))
sys.exit(1 if status else 0)
"""


def run(cmd, cwd):
    """Run a command; its output file, wall seconds, peak memory (MB) and bytes written."""
    known = set(os.listdir(cwd)) | {"stdout.txt", "stderr.txt", "use.txt"}
    out, err, use = (os.path.join(cwd, f) for f in ("stdout.txt", "stderr.txt", "use.txt"))
    with open(out, "wb") as o, open(err, "wb") as e:
        bad = subprocess.call([sys.executable, "-S", "-E", "-c", STARTER, cmd, use], cwd=cwd, stdout=o, stderr=e)
    if bad:
        with open(err, errors="replace") as e:
            raise RuntimeError("%s\n%s" % (cmd, e.read()[-2000:]))
    with open(use) as f:
        wall, peak = (float(x) for x in f.read().split())
    new = sum(os.path.getsize(os.path.join(cwd, f)) for f in os.listdir(cwd) if f not in known)
    return out, wall, peak / (1 << 20 if sys.platform == "darwin" else 1 << 10), new + os.path.getsize(out)


def sh(cmd, cwd):
    with open(run(cmd, cwd)[0]) as f:
        return f.read()


def version(tool, args):
    try:
        p = subprocess.run([tool] + args, capture_output=True, text=True, timeout=30)
        return (p.stdout or p.stderr).strip().splitlines()[0]
    except Exception as e:  # noqa: BLE001
        return "unknown (%s)" % e


def positions(path, chrom, s, L):
    """Depth of every position from lines "chrom pos depth" (missing positions are 0)."""
    got, seen, name = np.zeros(L, dtype=np.int64), 0, chrom.encode()
    with open(path, "rb") as f:
        while True:
            lines = f.readlines(1 << 24)
            if not lines:
                return got, seen
            x = b"".join(l for l in lines if not l.startswith(b"#")).split()
            c, p, v = x[0::3], np.array(x[1::3], dtype="S").astype(np.int64), np.array(x[2::3], dtype="S").astype(np.int64)
            keep = (np.array(c, dtype="S") == name) & (p >= s) & (p < s + L)
            got[p[keep] - s] = v[keep]
            seen += int(keep.sum())


def strata(specs, chrom, s, L):
    """[(name, mask)] of the region, "all" first and "other" last."""
    res, rest = [("all", np.ones(L, dtype=bool))], np.ones(L, dtype=bool)
    for spec in specs:
        name, _, path = spec.partition("=")
        if not path:
            sys.exit("--strata wants NAME=FILE.bed: " + spec)
        m, op = np.zeros(L, dtype=bool), gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as f:
            for l in f:
                x = l.split()
                if len(x) >= 3 and x[0] == chrom and x[1].isdigit():
                    a, b = max(int(x[1]) - (s - 1), 0), min(int(x[2]) - (s - 1), L)
                    if a < b:
                        m[a:b] = True
        rest &= ~m
        res.append((name, m))
        if not m.any():
            print("note: %s has no position in the region (other chromosome names or another reference build?)" % path)
    return res + [("other", rest)] if specs else res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True, help="BAM or CRAM, with an index")
    ap.add_argument("--region", required=True, help="chrom:start-end, 1-based inclusive")
    ap.add_argument("--policy", default="default", help="depthtrace policy: JSON file or inline form")
    ap.add_argument("--fasta", help="reference sequences (CRAM input)")
    ap.add_argument("--strata", action="append", default=[], metavar="NAME=BED")
    ap.add_argument("--depthtrace", default="depthtrace")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--mosdepth", default="mosdepth")
    ap.add_argument("--pandepth", default="pandepth")
    ap.add_argument("--report", default="crosscheck.tsv")
    a = ap.parse_args()
    bam = os.path.abspath(a.bam)
    chrom, _, rng = a.region.rpartition(":")
    s, e = (int(x) for x in rng.replace(",", "").split("-"))
    region, L = "%s:%d-%d" % (chrom, s, e), e - s + 1
    parts = strata(a.strata, chrom, s, L)
    if bam.lower().endswith(".cram") and not a.fasta:
        print("note: name the reference of the CRAM file with --fasta, the other tools do not run without it")
    work = tempfile.mkdtemp(prefix="crosscheck_")
    policy = os.path.abspath(a.policy) if os.path.exists(a.policy) else a.policy
    recipe = sh("%s recipe -A '%s' -i '%s' -R '%s'%s" % (a.depthtrace, policy, bam, region,
                " -r '%s'" % os.path.abspath(a.fasta) if a.fasta else ""), work)
    cmds, files = {}, []
    for line in recipe.splitlines():
        if line.startswith("printf"):  # the region as a file, one for each convention
            files.append(line)
        for tool in ("depthtrace depth", "samtools depth", "mosdepth", "pandepth"):
            if line.startswith(tool):
                cmd, _, note = line.partition("  # 无对应选项:")
                cmds[tool.split()[0]] = (cmd.strip(), note.strip())
    rows = [("tool", "stratum", "positions", "covered", "identical", "identical_pct", "max_abs_diff", "first_differences",
             "unmatched_rules", "wall_s", "peak_MB", "output_bytes", "version", "command")]
    for f in files:
        subprocess.run(f, shell=True, cwd=work, check=True)
    # depthtrace: the reference of the comparison
    out, *cost = run(a.depthtrace + cmds["depthtrace"][0][len("depthtrace"):], work)
    ref, seen = positions(out, chrom, s, L)
    assert seen == L, "depthtrace returned %d positions for %d" % (seen, L)

    def add(tool, ver, cmd, note, cost, got):
        size = "%.2f s, %d MB, output %.1f MB" % (cost[0], cost[1], cost[2] / 1e6)
        for name, m in parts:
            n, bad = int(m.sum()), np.nonzero((got != ref) & m)[0]
            top = int(np.abs(got[bad] - ref[bad]).max()) if len(bad) else 0
            first = ";".join("%s:%d=%d/%d" % (chrom, s + i, got[i], ref[i]) for i in bad[:10])
            pct = 100 * (n - len(bad)) / n if n else 100
            rows.append((tool, name, n, int((ref[m] > 0).sum()), n - len(bad), "%.3f" % pct, top, first, note,
                         "%.3f" % cost[0], "%.0f" % cost[1], cost[2], ver, cmd))
            if tool == "depthtrace":
                print("depthtrace %-10s %d positions, %d covered, mean depth %.2f" % (name, n, (ref[m] > 0).sum(), ref[m].mean() if n else 0),
                      "(%s)" % size if name == "all" else "")
            else:
                print("%-10s %-10s identical %d / %d (%.3f%%), max |diff| %d" % (tool, name, n - len(bad), n, pct, top),
                      "(%s)%s" % (size, "  [rules without an option: " + note + "]" if note else "") if name == "all" else "")

    def tool(name, path, args):
        """The command of a tool that is installed, or None."""
        if not shutil.which(path):
            print("%s: not found, skipped" % name)
            return None
        cmd, note = cmds[name]
        try:
            out, *cost = run(path + cmd[len(name):], work)
        except RuntimeError as err:
            print("%s: failed, skipped: %s" % (name, str(err).strip().splitlines()[-1]))
            return None
        return out, cost, version(path, args), cmd, note

    add("depthtrace", version(a.depthtrace, ["version"]), cmds["depthtrace"][0], "", cost, ref)
    r = tool("samtools", a.samtools, ["--version"])
    if r:
        out, cost, ver, cmd, note = r
        add("samtools", ver, cmd, note, cost, positions(out, chrom, s, L)[0])
    r = tool("mosdepth", a.mosdepth, ["--version"])
    if r:
        out, cost, ver, cmd, note = r
        got = np.zeros(L, dtype=np.int64)
        with gzip.open(os.path.join(work, "out.per-base.bed.gz"), "rt") as f:
            for l in f:
                c, x, y, v = l.rstrip("\n").split("\t")
                x, y = max(int(x), s - 1), min(int(y), e)
                if c == chrom and x < y:
                    got[x - (s - 1):y - (s - 1)] = int(v)
        add("mosdepth", ver, cmd, note, cost, got)
        for f in os.listdir(work):  # so that they are not taken for the output of PanDepth
            if f.startswith("out."):
                os.remove(os.path.join(work, f))
    r = tool("pandepth", a.pandepth, ["-h"])
    if r:
        out, cost, ver, cmd, note = r
        total = covered = None
        for fn in [f for f in os.listdir(work) if f.startswith("out.") and "stat" in f]:
            op = gzip.open if fn.endswith(".gz") else open
            with op(os.path.join(work, fn), "rt") as f:
                for l in f:
                    x = l.rstrip("\n").split("\t")
                    if x[0] == chrom and len(x) >= 6 and x[1].isdigit():
                        covered, total = int(x[-4]), int(x[-3])
        same = total == int(ref.sum()) and covered == int((ref > 0).sum())
        text = "TotalDepth %s vs %d, CoveredSite %s vs %d (%s)" % (total, ref.sum(), covered, (ref > 0).sum(), "equal" if same else "DIFFERENT")
        rows.append(("pandepth", "all", L, "", "", "", "", text, note, "%.3f" % cost[0], "%.0f" % cost[1], cost[2], ver, cmd))
        print("pandepth   all        %s (%.2f s, %d MB)%s" % (text, cost[0], cost[1], "  [rules without an option: " + note + "]" if note else ""))
    with open(a.report, "w") as f:
        f.write("# depthtrace crosscheck: %s %s policy %s\n" % (bam, region, a.policy))
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print("report:", a.report)
    shutil.rmtree(work)


if __name__ == "__main__":
    sys.exit(main())
