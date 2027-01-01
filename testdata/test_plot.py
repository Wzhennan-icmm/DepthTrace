#!/usr/bin/env python3
"""Check `depthtrace plot`: valid SVG/PDF output, batch mode, and that the
statistics printed in each figure header match the depth oracle."""
import gzip
import math
import os
import pickle
import re
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402
import __main__  # noqa: E402
__main__.Rec = simbam.Rec

BIN, DATA = sys.argv[1], sys.argv[2]


def fmt_depth(v):  # same rule as the GUI / plot.go
    if v >= 1000:
        return f"{round(v):,}"
    if v >= 100:
        return f"{v:.0f}"
    if v >= 10:
        return f"{v:.1f}"
    return f"{v:.2f}"


def main():
    refs, recs = pickle.load(open(os.path.join(DATA, "A.pkl"), "rb"))
    orc = simbam.Oracle(refs, recs)
    tid = {n: i for i, (n, _) in enumerate(refs)}
    tmp = tempfile.mkdtemp()
    bam = os.path.join(DATA, "A_bai.bam")
    checks = fails = 0
    cases = [("chrA:200,001-420,000", "auto", "svg", [], {}), ("chrA:599,001-601,000", "bar", "svg", ["-q", "20"], dict(mapq=20)),
             ("chrB:1-300,000", "point", "pdf", ["-s"], dict(no_overlap=True)), ("chrA", "heat", "svg", [], {}),
             ("chrE:1-2:5,001-45,000", "pointline", "pdf", ["-J"], dict(count_del=True)), ("chrA:1-5,000", "line", "svg", ["-x", "0"], dict(excl=0)),
             ("chrA:100,001-300,000", "area", "svg", ["-u", "-P", "-minid", "90", "-minlen", "1k"], None),
             ("chrA:100,001-300,000", "area", "svg", ["-u", "-P", "-minid", "80", "-minlen", "1000"],
              dict(unique=True, primary=True, minid=0.8, minlen=1000)),
             ("chrB:1-300,000", "step", "pdf", ["-unique", "-minid", "0.95"], dict(unique=True, minid=0.95))]
    for region, style, fmt, fa, fo in cases:
        out = os.path.join(tmp, "f." + fmt)
        p = subprocess.run([BIN, "plot", "-i", bam, "-R", region, "-style", style, "-o", out, "-t", "2"] + fa, capture_output=True, text=True)
        checks += 1
        if fo is None:  # invalid option value must be rejected
            if p.returncode == 0:
                fails += 1
                print("FAIL accepted", fa)
            else:
                print("ok  rejected", " ".join(fa))
            continue
        if p.returncode != 0 or not os.path.exists(out):
            fails += 1
            print("FAIL run", region, style, p.stderr)
            continue
        m = re.match(r"(.+?)(?::([\d,]+)-([\d,]+))?$", region)
        name = m.group(1)
        s = int(m.group(2).replace(",", "")) - 1 if m.group(2) else 0
        e = int(m.group(3).replace(",", "")) if m.group(3) else refs[tid[name]][1]
        d = orc.depth(tid[name], s, e, **fo)
        L = e - s
        mean, cov = d.sum() / L, 100 * np.count_nonzero(d) / L
        median = float(np.sort(d)[max(0, math.ceil(0.5 * L) - 1)])
        if fmt == "svg":
            root = ET.parse(out).getroot()  # well-formed XML
            texts = [t.text or "" for t in root.iter("{http://www.w3.org/2000/svg}text")]
            want = f"均值 {fmt_depth(mean)}× · 中位数 {fmt_depth(median)}× · 覆盖度 {cov:.2f}%"
        else:
            q = subprocess.run(["qpdf", "--check", out], capture_output=True, text=True)
            ok_pdf = q.returncode == 0
            raw = open(out, "rb").read().decode("latin-1")
            texts = [t.replace("\\327", "×").replace("\\267", "·") for t in re.findall(r"\((.*?)\) Tj", raw)]
            want = f"mean {fmt_depth(mean)}× · median {fmt_depth(median)}× · coverage {cov:.2f}%"
            if not ok_pdf:
                fails += 1
                print("FAIL qpdf", region, q.stdout[-200:])
                continue
        cap = {"unique": ("唯一比对", "unique reads"), "primary": ("最优比对", "primary alignments")}
        missing = [k for k in cap if fo.get(k) and not any(cap[k][fmt == "pdf"] in t for t in texts)]
        if missing:
            fails += 1
            print("FAIL caption lacks", missing, region)
        elif want in texts:
            print(f"ok  {fmt}  {style:9s} {region:24s} {want}")
        else:
            fails += 1
            print("FAIL header", region, style, "want", want, "got", [t for t in texts if "×" in t][:2])
        # the curve in the picture, read with the scales that the panel states, against the depth
        g = [x for x in root.iter("{http://www.w3.org/2000/svg}g") if x.get("id") == "depth"] if fmt == "svg" and style in ("area", "step") else []
        if g:
            checks += 1
            (x0, x1, a, b), (y0, y1, lo, hi) = (list(map(float, g[0].get(k).split())) for k in ("data-x", "data-y"))
            line = [q for q in g[0].iter("{http://www.w3.org/2000/svg}path") if q.get("fill") == "none" and q.get("stroke") == "#257de0"][-1].get("d")
            pt = [(a + (float(x) - x0) / (x1 - x0) * (b - a), lo + (float(y) - y0) / (y1 - y0) * (hi - lo)) for x, y in re.findall(r"[ML]([-\d.]+) ([-\d.]+)", line)]
            steps = [(round(pt[i][0]), round(pt[i + 1][0]), pt[i][1]) for i in range(0, len(pt), 2)]
            tol = 0.006 * (hi - lo) / abs(y0 - y1) + 1e-9
            near = lambda p, q, v: any(abs(d[max(p + i - s, 0):q + j - s].mean() - min(v, 1e9)) <= tol for i in (0, -1, 1) for j in (0, -1, 1) if q + j > p + i)
            bad = [z for z in steps if d[z[0] - s:z[1] - s].mean() <= hi and not near(*z)]
            if bad or steps[0][0] != s or steps[-1][1] != e or any(u[1] != v[0] for u, v in zip(steps, steps[1:])):
                fails += 1
                print("FAIL curve", region, len(steps), bad[:3])
            else:
                print(f"ok  curve {region:23s} {len(steps)} values read from the picture")
        # the per-base text written next to the figure (auto: plain text up to 1 Mb)
        checks += 1
        rows = open(out[:-len(fmt) - 1] + ".depth.txt").read().splitlines()
        exp = ["%s\t%d\t%d" % (name, s + i + 1, d[i]) for i in range(L)]
        if rows[0].split("\t")[:2] == ["#Chr", "Pos"] and len(rows[0].split("\t")) == 3 and rows[1:] == exp:
            print(f"ok  text {region:24s} {L} bases")
        else:
            fails += 1
            print("FAIL text", region, rows[:3], exp[:2])
    # several samples, one without the chromosome (NA); -text gz / no
    for opt, fn in (("auto", "m.depth.txt"), ("gz", "m.depth.txt.gz"), ("no", None)):
        for f in os.listdir(tmp):
            if f.startswith("m."):
                os.remove(os.path.join(tmp, f))
        p = subprocess.run([BIN, "plot", "-i", bam, "-i", os.path.join(DATA, "A_csi.bam"), "-i", os.path.join(DATA, "B_csi.bam"),
                            "-R", "chrA:300,001-340,000", "-u", "-text", opt, "-o", os.path.join(tmp, "m.svg")], capture_output=True, text=True)
        checks += 1
        made = sorted(f for f in os.listdir(tmp) if f.startswith("m.") and f != "m.svg")
        if fn is None:
            ok = p.returncode == 0 and made == []
        else:
            raw = open(os.path.join(tmp, fn), "rb").read()
            rows = (gzip.decompress(raw) if fn.endswith(".gz") else raw).decode().splitlines()
            d = orc.depth(tid["chrA"], 300_000, 340_000, unique=True)
            exp = ["chrA\t%d\t%d\t%d\tNA" % (300_001 + i, d[i], d[i]) for i in range(40_000)]
            ok = p.returncode == 0 and made == [fn] and len(rows[0].split("\t")) == 5 and rows[1:] == exp
            ok = ok and (not fn.endswith(".gz") or raw[12:14] == b"BC")  # BGZF
        if ok:
            print(f"ok  text -text {opt}: {made} (3 samples, B has no chrA -> NA)")
        else:
            fails += 1
            print("FAIL text -text", opt, made, p.stderr[-300:])
    # window statistics (-w / -step) next to the figure
    def win_rows(name, d, s, e, w, st, nsamp, na):
        rows, k = [], max(0, (s - w) // st)
        while k * st < e:
            a, b = max(k * st, s), min(k * st + w, e)
            if a < b:
                seg, L = d[a - s:b - s], b - a
                cov, tot = int(np.count_nonzero(seg)), int(seg.sum())
                one = "\t%d\t%d\t%.2f\t%.2f" % (cov, tot, 100 * cov / L, tot / L)
                rows.append("%s\t%d\t%d\t%d" % (name, a + 1, b, L) + one * nsamp + "\tNA\tNA\tNA\tNA" * na)
            k += 1
        return rows
    for ins, w, st, fo in (([bam], 5000, None, {}), ([bam, os.path.join(DATA, "A_csi.bam"), os.path.join(DATA, "B_csi.bam")], 10_000, 2000, dict(unique=True)),
                           ([bam], 1000, 1500, dict(primary=True))):
        for f in os.listdir(tmp):
            if f.startswith("w."):
                os.remove(os.path.join(tmp, f))
        args = [BIN, "plot", "-R", "chrA:123,457-345,678", "-w", str(w), "-o", os.path.join(tmp, "w.svg"), "-text", "no"]
        for x in ins:
            args += ["-i", x]
        if st:
            args += ["-step", str(st)]
        args += ["-u"] if fo.get("unique") else (["-P"] if fo.get("primary") else [])
        p = subprocess.run(args, capture_output=True, text=True)
        checks += 1
        rows = open(os.path.join(tmp, "w.win.txt")).read().splitlines() if p.returncode == 0 else []
        hdr = rows[0].split("\t") if rows else []
        nA = 2 if len(ins) == 3 else 1
        exp = win_rows("chrA", orc.depth(tid["chrA"], 123_456, 345_678, **fo), 123_456, 345_678, w, st or w, nA, len(ins) - nA)
        svg = open(os.path.join(tmp, "w.svg"), encoding="utf-8").read() if p.returncode == 0 else ""
        cap = ("窗口 %s · 步长 %s" % (("10 kb", "2 kb") if w == 10_000 else ("1 kb", "1.5 kb"))) if st else "bin 5 kb"
        ok = rows[1:] == exp and len(hdr) == 4 + 4 * len(ins) and (len(ins) == 1 and hdr[4] == "CoveredSite" or hdr[4].endswith("_CoveredSite"))
        if ok and cap in svg and not os.path.exists(os.path.join(tmp, "w.depth.txt")):
            print(f"ok  win.txt -w {w} -step {st}: {len(exp)} windows, {len(ins)} samples, caption '{cap}'")
        else:
            fails += 1
            print("FAIL win.txt", w, st, p.stderr[-300:], rows[:2], exp[:2], cap in svg)
    # more than a million windows: .win.txt.gz (BGZF)
    bigB = os.path.join(DATA, "B_csi.bam")
    with open(os.path.join(DATA, "B.pkl"), "rb") as fh:
        refsB, recsB = pickle.load(fh)
    orcB = simbam.Oracle(refsB, recsB)
    nameB = refsB[0][0]
    p = subprocess.run([BIN, "plot", "-i", bigB, "-R", "%s:300,000,001-301,100,000" % nameB, "-w", "1", "-text", "no",
                        "-o", os.path.join(tmp, "big.svg")], capture_output=True, text=True)
    checks += 1
    ok = False
    if p.returncode == 0 and os.path.exists(os.path.join(tmp, "big.win.txt.gz")):
        raw = open(os.path.join(tmp, "big.win.txt.gz"), "rb").read()
        rows = gzip.decompress(raw).decode().splitlines()
        d = orcB.depth(0, 300_000_000, 301_100_000)
        pos = np.arange(300_000_001, 301_100_001)
        cov = (d > 0).astype(int)
        exp = ["%s\t%d\t%d\t1\t%d\t%d\t%.2f\t%.2f" % (nameB, x, x, c, v, 100.0 * c, v) for x, c, v in zip(pos[:2000], cov[:2000], d[:2000])]
        ok = raw[12:14] == b"BC" and len(rows) == 1_100_001 and rows[1:2001] == exp and rows[-1].split("\t")[1] == "301100000"
    if ok:
        print("ok  1.1M windows -> big.win.txt.gz (BGZF)")
    else:
        fails += 1
        print("FAIL big windows", p.stderr[-300:])
    p = subprocess.run([BIN, "plot", "-i", bam, "-R", "chrA:1-5000", "-step", "100", "-o", os.path.join(tmp, "x.svg")], capture_output=True, text=True)
    checks += 1
    if p.returncode == 2:
        print("ok  rejected -step without -w")
    else:
        fails += 1
        print("FAIL -step without -w accepted")
    # batch by gene list (annotation simulated the same way as in test_annot.py)
    import test_annot  # noqa: E402
    gtf = os.path.join(tmp, "genes.gtf")
    test_annot.write_gtf(gtf, test_annot.simulate_genes(refs))
    gdir = os.path.join(tmp, "genes")
    p = subprocess.run([BIN, "plot", "-i", bam, "-g", gtf, "-G", "ctg4,TP35,NO_SUCH,G007", "-o", gdir],
                       capture_output=True, text=True)
    checks += 1
    files = sorted(os.listdir(gdir)) if os.path.isdir(gdir) else []
    txts = [f for f in files if f.endswith(".depth.txt")]
    html = open(os.path.join(gdir, "index.html")).read() if "index.html" in files else ""
    if p.returncode == 0 and len([f for f in files if f.endswith(".svg")]) == 3 and "index.html" in files and "NO_SUCH" in p.stderr \
            and len(txts) == 3 and all('href="%s"' % t in html for t in txts):
        print("ok  batch -G: 3 figures + 3 per-base texts + index.html, unknown gene reported")
    else:
        fails += 1
        print("FAIL batch -G", files, p.stderr)
    shutil.rmtree(tmp)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
