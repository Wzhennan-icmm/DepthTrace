#!/usr/bin/env python3
"""Threshold intervals, totals, comparison figure, rule scan, cohort and
two-BAM comparison against independent answers.

usage: test_features.py BIN SIMDATA_DIR [names of tests]

Depths come from the oracle of simbam.py (computed from the simulated
alignments), states, sums and frequencies from numpy.
"""
import base64, json, os, pickle, random, re, shutil, subprocess, sys, tempfile
import xml.dom.minidom

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mincase, scenario_gen, simbam  # noqa: E402
from simbam import Oracle  # noqa: E402
import __main__  # noqa: E402
__main__.Rec = simbam.Rec

BIN, DATA = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("FAIL " + msg, flush=True)


def run(*args, ok=(0,), **kw):
    p = subprocess.run([BIN] + [str(a) for a in args], capture_output=True, text=True, **kw)
    if ok is not None and p.returncode not in ok:
        raise RuntimeError("%s: exit %d\n%s" % (" ".join(map(str, args)), p.returncode, p.stderr))
    return p


def manifest(d):
    return json.load(open(os.path.join(d, "manifest.json")))


def table(path, head_prefix="#"):
    """rows of a TSV as dicts; the header is the last line starting with one #
    before the data"""
    head, rows = None, []
    for l in open(path, encoding="utf-8"):
        l = l.rstrip("\n")
        if l.startswith("track") or l.startswith("# "):
            continue
        if l.startswith("#"):
            if rows:
                break
            head = l[1:].split("\t")
            continue
        rows.append(dict(zip(head, l.split("\t"))))
    return rows


class Sim:
    def __init__(self, name, bam):
        self.refs, self.recs = pickle.load(open(os.path.join(DATA, name + ".pkl"), "rb"))
        self.bam = os.path.join(DATA, bam)
        self.o = Oracle(self.refs, self.recs)
        self.ids = {n: i for i, (n, l) in enumerate(self.refs)}

    def depth(self, tid, s, e, **p):
        return self.o.depth(tid, s, e, **p)


RULES = [("default", {}), ("q=30", dict(mapq=30)), ("s", dict(no_overlap=True)), ("P,s,q=20", dict(primary=True, no_overlap=True, mapq=20)),
         ("u", dict(unique=True)), ("J", dict(count_del=True)), ("bq=35", dict(bq=35)), ("bq=33,s", dict(bq=33, no_overlap=True)),
         ("s=first", dict(no_overlap="first")), ("bq=33,s=first", dict(bq=33, no_overlap="first")),
         ("u,mapq255=drop,minid=0.95", dict(unique=True, mapq255_drop=True, minid=0.95)), ("minlen=150,x=0", dict(minlen=150, excl=0))]


def policy_ok(sim):
    """keyword names of the oracle differ between versions of simbam: probe"""
    for n, p in RULES:
        sim.depth(0, 100000, 100010, **p)


def random_bed(rng, refs, n, overlap=True, maxlen=4000):
    out = []
    for _ in range(n):
        t = rng.randrange(len(refs))
        L = refs[t][1]
        s = rng.randrange(max(1, L - 10))
        e = min(L, s + rng.choice((1, 7, 120, 900, maxlen)))
        out.append((t, s, e))
        if overlap and rng.random() < 0.4:
            out.append((t, max(0, s - rng.randrange(1, 300)), min(L, (s + e) // 2 + 1)))
        if overlap and rng.random() < 0.1:
            out.append((t, s, e))
    rng.shuffle(out)
    return out


def write_bed(path, refs, bed):
    with open(path, "w") as f:
        for i, (t, s, e) in enumerate(bed):
            f.write("%s\t%d\t%d\tt%d\n" % (refs[t][0], s, e, i))


def union_of(bed):
    by = {}
    for t, s, e in sorted(bed):
        u = by.setdefault(t, [])
        if u and s <= u[-1][1]:
            u[-1][1] = max(u[-1][1], e)
        else:
            u.append([s, e])
    return [(t, s, e) for t in sorted(by) for s, e in by[t]]


# ---------------------------------------------------------------- totals, threshold intervals
STATES = {(0, 0): "always_low", (1, 0): "newly_below", (0, 1): "newly_above", (1, 1): "always_sufficient"}


def states(dA, dB, T, start):
    """runs of constant state: (start, end, state, sums and extremes)"""
    st = (dA >= T).astype(int) * 2 + (dB >= T).astype(int)
    cut = np.flatnonzero(np.diff(st)) + 1
    out = []
    for a, b in zip(np.r_[0, cut], np.r_[cut, len(st)]):
        k = st[a]
        out.append((start + a, start + b, STATES[(k >> 1, k & 1)], int(dA[a:b].sum()), int(dB[a:b].sum()),
                    int(dA[a:b].min()), int(dB[a:b].min()), int(dA[a:b].max()), int(dB[a:b].max())))
    return out


def totals_and_flips(tmp, sim):
    rng = random.Random(3)
    # the two intervals of the report
    open("two.bed", "w").write("c\t0\t100\tfirst\nc\t50\t150\tsecond\n")
    mincase.make(".")
    run("compare", "-i", "case.bam", "-b", "two.bed", "-A", "default", "-B", "q=30", "-T", "1,2", "-o", "tw")
    s = manifest("tw")["summary"]
    check(s["by_row"]["length"] == 200 and s["by_union"]["length"] == 150 and s["by_row"]["intervals"] == 2 and s["by_union"]["regions"] == 1,
          "[0,100) and [50,150): 200 bp by row, 150 bp by union")
    check((s["by_row"]["A_sum"], s["by_union"]["A_sum"]) == (100, 100) and s["A_sum"] == s["by_row"]["A_sum"], "their sums")
    t = {r["basis"]: r for r in table("tw/totals.tsv")}
    check(t["by_row"]["length"] == "200" and t["by_union"]["length"] == "150" and t["by_union"]["A_mean"] == "0.667", "totals.tsv names both denominators")
    check([r["name"] for r in table("tw/intervals.tsv")] == ["first", "second"], "rows keep their order")
    for k in range(6):
        bed = random_bed(rng, sim.refs, rng.choice((3, 25, 80)))
        write_bed("r.bed", sim.refs, bed)
        (na, pa), (nb, pb) = rng.sample(RULES, 2)
        T = sorted(rng.sample((1, 3, 8, 15), 2))
        ev = rng.random() < 0.5
        run("compare", "-i", sim.bam, "-b", "r.bed", "-A", na, "-B", nb, "-T", "%d,%d" % tuple(T), "-o", "x", "-t", rng.choice((1, 3)), "-flips", "all", *(["-evidence"] if ev else []))
        what = "%s vs %s, %d rows%s" % (na, nb, len(bed), ", evidence" if ev else "")
        row = dict(length=0, A_sum=0, B_sum=0)
        lost = {t: [0, 0] for t in T}
        for t, s, e in bed:
            a, b = sim.depth(t, s, e, **pa), sim.depth(t, s, e, **pb)
            row["length"] += e - s
            row["A_sum"] += int(a.sum())
            row["B_sum"] += int(b.sum())
            for x in T:
                lost[x][0] += int(((a >= x) & (b < x)).sum())
                lost[x][1] += int(((b >= x) & (a < x)).sum())
        m = manifest("x")["summary"]
        check(all(m["by_row"][q] == v == (m[q] if q != "length" else v) for q, v in row.items()) and
              all([m["by_row"]["lost_%d" % x], m["by_row"]["gained_%d" % x]] == lost[x] for x in T), "%s: totals by row" % what)
        uni = union_of(bed)
        want = {x: [] for x in T}
        u = dict(length=0, A_sum=0, B_sum=0)
        for t, s, e in uni:
            a, b = sim.depth(t, s, e, **pa), sim.depth(t, s, e, **pb)
            u["length"] += e - s
            u["A_sum"] += int(a.sum())
            u["B_sum"] += int(b.sum())
            for x in T:
                want[x] += [(sim.refs[t][0],) + r for r in states(a, b, x, s)]
        check(all(m["by_union"][q] == v for q, v in u.items()) and m["by_union"]["regions"] == len(uni), "%s: totals by union" % what)
        for x in T:
            got = [(r["chrom"], int(r["start"]), int(r["end"]), r["state"], None, None, int(r["A_min"]), int(r["B_min"]), int(r["A_max"]), int(r["B_max"]), float(r["A_mean"]), float(r["B_mean"]))
                   for r in table("x/threshold_%d.bed" % x)]
            exp = [(c, s, e, st, None, None, a0, b0, a1, b1, round(sa / (e - s), 3), round(sb / (e - s), 3)) for c, s, e, st, sa, sb, a0, b0, a1, b1 in want[x]]
            ok = len(got) == len(exp) and all(g[:4] == w[:4] and g[6:10] == w[6:10] and abs(g[10] - w[10]) < 1.1e-3 and abs(g[11] - w[11]) < 1.1e-3 for g, w in zip(got, exp))
            check(ok, "%s: threshold_%d.bed partitions the union into states (%d runs)" % (what, x, len(exp)))
            below = sum(e - s for _, s, e, st, *_ in want[x] if st == "newly_below")
            check(m["by_union"]["lost_%d" % x] == below, "%s: newly_below %d bp = lost_%d of the union" % (what, below, x))
        d = m["by_union"]["A_sum"] - m["by_union"]["B_sum"]
        check(d == m["by_union"]["plus"] - m["by_union"]["minus"] == m["by_union"]["A_only_bases"] - m["by_union"]["B_only_bases"] + m["by_union"]["counting_bases"],
              "%s: net = plus - minus = the parts" % what)
        kinds = [l.split("\t") for l in open("x/totals.tsv") if l.startswith("by_union\t") and l.split("\t")[1] in ("A_only", "B_only", "counting")]
        if ev:
            check(sum(int(l[3]) for l in kinds) == m["evidence_records"], "%s: every differing record once over the union" % what)
    # changes only
    run("compare", "-i", sim.bam, "-b", "r.bed", "-A", na, "-B", nb, "-T", T[0], "-o", "y", "-flips", "changes")
    a = [r for r in table("x/threshold_%d.bed" % T[0]) if r["state"].startswith("newly")]
    check(table("y/threshold_%d.bed" % T[0]) == a, "-flips changes keeps exactly the changed runs")


def scenario(tmp, sim):
    scenario_gen.main("scen")
    run("compare", "-i", "scen/scenario.bam", "-R", "chrS", "-A", "default", "-B", "q=30,P,s", "-T", "20,10", "-o", "sc", "-fig", "svg,pdf")
    rows = table("sc/threshold_20.bed")
    n = sum(int(r["end"]) - int(r["start"]) for r in rows if r["state"] == "newly_below")
    check(n == 12988, "scenario: newly below 20x covers %d bp" % n)
    dele = [r for r in rows if int(r["start"]) <= 60500 and int(r["end"]) >= 61500]
    check(len(dele) == 1 and dele[0]["state"] == "always_low" and int(dele[0]["A_min"]) == 0 and not any(r["state"] == "newly_below" and int(r["A_min"]) < 20 for r in rows),
          "scenario: the planted deletion is always_low, not newly below")
    # intervals command: genes, filters, reasons, evidence
    open("g.gff3", "w").write("chrS\ts\tgene\t30001\t40000\t.\t+\t.\tID=g1;Name=DUPA\nchrS\ts\tmRNA\t30001\t40000\t.\t+\t.\tID=t1;Parent=g1\n"
                              "chrS\ts\texon\t31001\t33000\t.\t+\t.\tParent=t1\nchrS\ts\tCDS\t31001\t32000\t.\t+\t0\tParent=t1\n"
                              "chrS\ts\tgene\t59001\t63000\t.\t-\t.\tID=g2;Name=DELG\nchrS\ts\tmRNA\t59001\t63000\t.\t-\t.\tID=t2;Parent=g2\nchrS\ts\texon\t59001\t63000\t.\t-\t.\tParent=t2\n")
    run("intervals", "-manifest", "sc/manifest.json", "-T", 20, "-state", "below", "-o", "all.bed")
    al = table("all.bed")
    check(sum(int(r["state_bases"]) for r in al) == 12988, "intervals: the same 12,988 bp")
    run("intervals", "-manifest", "sc/manifest.json", "-T", 20, "-state", "below", "-g", "g.gff3", "-G", "DUPA", "-f", "exon", "-evidence", "ev.tsv", "-o", "gene.bed")
    ge = table("gene.bed")
    clip = [(max(int(r["start"]), 31000), min(int(r["end"]), 33000)) for r in al if int(r["start"]) < 33000 and int(r["end"]) > 31000]
    check([(int(r["start"]), int(r["end"])) for r in ge] == clip and all(r["genes"] == "DUPA" for r in ge), "intervals -G -f exon: the parts inside the exon")
    check(all("A_only:mapq=" in r["reasons"] for r in ge), "intervals name the main reason (%s)" % ge[0]["reasons"])
    ev = table("ev.tsv")
    ids = {i for r in ev for i in r["interval_ids"].split(",")}
    check(ev and ids <= {r["id"] for r in ge} | set() or any(".." in i for i in ids), "evidence rows refer to the listed intervals")
    p = run("evidence", "-manifest", "sc/manifest.json", "-R", ge[0]["locus"])
    check(p.stdout.count("\n") > 4, "the locus column goes straight into evidence -R")
    m = run("intervals", "-manifest", "sc/manifest.json", "-T", 20, "-state", "below", "-merge", 100, "-minlen", 1000, "-o", "big.bed")
    big = table("big.bed")
    check(all(int(r["state_bases"]) >= 1000 and int(r["length"]) >= int(r["state_bases"]) for r in big) and len(big) <= 4, "intervals -merge -minlen: %d large intervals" % len(big))
    # -G picks the compared regions
    run("compare", "-i", "scen/scenario.bam", "-g", "g.gff3", "-G", "DUPA,DELG", "-f", "exon", "-A", "default", "-B", "q=30", "-o", "gg")
    check([(r["name"], r["start"], r["end"]) for r in table("gg/intervals.tsv")] == [("DUPA:exon1", "31000", "33000"), ("DELG:exon1", "59000", "63000")], "compare -G -f exon")
    check(run("replay", "-manifest", "gg/manifest.json", "-o", "gg_r").returncode == 0, "a run with annotation replays")
    os.rename("g.gff3", "g2.gff3")
    p = run("replay", "-manifest", "gg/manifest.json", "-o", "gg_r", ok=None)
    check(p.returncode == 2 and "注释文件不存在" in p.stderr, "replay without the annotation file: clear error")
    check(run("replay", "-manifest", "gg/manifest.json", "-g", "g2.gff3", "-o", "gg_r").returncode == 0, "replay -g gives its new place")
    p = run("compare", "-i", "scen/scenario.bam", "-g", "g2.gff3", "-G", "NOPE", "-A", "default", "-B", "q=30", "-o", "gg", ok=None)
    check(p.returncode == 2 and "NOPE" in p.stderr, "an unknown gene is an error")


# ---------------------------------------------------------------- figure
def svg_text(path):
    d = xml.dom.minidom.parse(path)
    return ["".join(c.data for c in t.childNodes) for t in d.getElementsByTagName("text")]


def fig_curves(path, panel):
    """The curves of a panel of an SVG figure as {(fill, stroke): [(from, to,
    value)]}, in coordinates and depths: data-x and data-y of the group give
    two pixel positions and what they stand for. Steps are read as they are
    drawn, two corners for every bin."""
    d = xml.dom.minidom.parse(path)
    g = [x for x in d.getElementsByTagName("g") if x.getAttribute("id") == panel][0]
    (x0, x1, a, b), (y0, y1, lo, hi) = (list(map(float, g.getAttribute(k).split())) for k in ("data-x", "data-y"))
    out = {}
    for q in g.getElementsByTagName("path"):
        p = [(a + (float(x) - x0) / (x1 - x0) * (b - a), lo + (float(y) - y0) / (y1 - y0) * (hi - lo)) for x, y in re.findall(r"[ML]([-\d.]+) ([-\d.]+)", q.getAttribute("d"))]
        out.setdefault((q.getAttribute("fill"), q.getAttribute("stroke")), []).append([(p[i][0], p[i + 1][0], p[i][1]) for i in range(0, len(p) - 1, 2)])
    return out


def same_curve(steps, d, start, binsize, scale, pixel):
    """steps against the means of the array d (from start on) in bins; pixel
    is the size of a hundredth of a pixel in coordinates."""
    k, want = start, []
    while k < start + len(d):
        e = min((k // binsize + 1) * binsize, start + len(d))
        want.append((k, e, d[k - start:e - start].mean()))
        k = e
    return len(steps) == len(want) and all(abs(s[0] - w[0]) <= pixel and abs(s[1] - w[1]) <= pixel and abs(s[2] - w[2]) <= scale for s, w in zip(steps, want))


def fig_sums(path):
    rows = table(path)
    return {k: sum(int(r[k]) for r in rows) for k in rows[0] if k not in ("chrom", "start", "end") and "mean" not in k}, rows


def figure(tmp, sim):
    mincase.make(".")
    base = None
    for b in (0, 1, 3, 10, 50, 77, 1000):
        run("compare", "-i", "case.bam", "-R", "c:1-300", "-A", "s", "-B", "s,q=30", "-T", "1", "-fig", "svg,pdf", "-figbin", b, "-o", "f%d" % b)
        s, rows = fig_sums("f%d/figure.tsv" % b)
        check(s["delta_sum"] == 0 and s["plus"] == 100 and s["minus"] == 100 and s["A_only"] == 100 and s["mate_transfer_minus"] == 100,
              "bin %d: net 0, +100 (one end only under A) and -100 (its bases move to the mate)" % b)
        base = base or s
        check(s == base, "bin %d: column totals do not depend on the bin" % b)
        for f in ("totals.tsv", "intervals.tsv", "reasons.tsv", "threshold_1.bed", "depth_delta.bedGraph"):
            check(open("f%d/%s" % (b, f)).read() == open("f0/" + f).read(), "bin %d: %s unchanged" % (b, f))
    t = " ".join(svg_text("f0/figure.svg"))
    check("+100 / −100" in t and "净差 A−B 0" in t, "the figure states +100 / -100, net 0")
    d = xml.dom.minidom.parse("f0/figure.svg")
    d = [g for g in d.getElementsByTagName("g") if g.getAttribute("id") == "contributions"][0]
    fills = [p.getAttribute("d") for p in d.getElementsByTagName("path") if p.getAttribute("fill") == "#257de0"]
    mins = [p.getAttribute("d") for p in d.getElementsByTagName("path") if p.getAttribute("fill") == "#00b894"]
    ys = lambda ds: [float(y) for q in ds for y in re.findall(r"[ML][-\d.]+ ([-\d.]+)", q)]
    check(fills and mins and max(ys(fills)) <= min(ys(mins)) + 0.01 and max(ys(fills)) - min(ys(fills)) > 40 and max(ys(mins)) - min(ys(mins)) > 40,
          "both contributions are drawn, on either side of zero")
    if shutil.which("qpdf"):
        p = subprocess.run(["qpdf", "--check", "f0/figure.pdf"], capture_output=True, text=True)
        check(p.returncode == 0, "the PDF is valid")
    # figure command on real structure: sums per bin equal the oracle
    run("compare", "-i", sim.bam, "-R", "chrA:120001-150000", "-A", "J", "-B", "s,bq=33", "-T", "5,12", "-o", "fa")
    run("figure", "-manifest", "fa/manifest.json", "-R", "chrA:125,001-131,000", "-figbin", 70, "-o", "one.svg", "-lang", "en")
    a, b = sim.depth(0, 125000, 131000, count_del=True), sim.depth(0, 125000, 131000, no_overlap=True, bq=33)
    s, rows = fig_sums("one.tsv")
    ok = all(int(r["A_sum"]) == a[int(r["start"]) - 125000:int(r["end"]) - 125000].sum() and int(r["B_sum"]) == b[int(r["start"]) - 125000:int(r["end"]) - 125000].sum()
             and int(r["plus"]) - int(r["minus"]) == int(r["A_sum"]) - int(r["B_sum"]) for r in rows)
    check(ok and len(rows) == (131000 - 1) // 70 - 125000 // 70 + 1, "figure table: every bin equals the oracle (%d bins)" % len(rows))
    got = [(int(r["start"]), int(r["end"]), r["state"]) for r in table("one.threshold_12.bed")]
    check(got == [x[:3] for x in states(a, b, 12, 125000)], "figure: threshold intervals per base")
    check(any("Contributions" in x for x in svg_text("one.svg")), "figure -lang en")
    # what is drawn is what was counted
    dep, con = fig_curves("one.svg", "depth"), fig_curves("one.svg", "contributions")
    for key, want, cur, what in ((("none", "#257de0"), a, dep, "A"), (("none", "#f47230"), b, dep, "B"), (("none", "#191919"), a.astype(float) - b, con, "A-B")):
        check(len(cur[key]) == 1 and same_curve(cur[key][0], want, 125000, 70, 0.02, 0.2), "figure: the curve of %s, read from the picture, is the depth" % what)
    p = run("compare", "-i", sim.bam, "-R", "chrA:120001-150000", "-A", "J", "-B", "s", "-fig", "png", "-o", "fb", ok=None)
    check(p.returncode == 2, "-fig png is refused")
    # many regions: those that change most
    bed = random_bed(random.Random(9), sim.refs, 12, overlap=False)
    write_bed("m.bed", sim.refs, bed)
    run("compare", "-i", sim.bam, "-b", "m.bed", "-A", "default", "-B", "q=30", "-fig", "svg", "-figmax", 3, "-o", "fm")
    check(len([f for f in os.listdir("fm") if f.endswith(".svg")]) == 3, "-figmax limits the figures")
    check(run("replay", "-manifest", "fm/manifest.json", "-o", "fm_r").returncode == 0 and run("verify", "-manifest", "fm/manifest.json").returncode == 0, "figures do not disturb replay and verify")


# ---------------------------------------------------------------- scan
def expand(path, col, start, end, conv=int):
    out = [None] * (end - start)
    for r in table(path):
        for x in range(max(int(r["start"]), start), min(int(r["end"]), end)):
            out[x - start] = conv(r[col])
    return out


def scan(tmp, sim):
    rng = random.Random(21)
    for k in range(5):
        t = rng.choice((0, 1))
        s = rng.randrange(20000, min(sim.refs[t][1], 400000) - 9000)
        e = s + rng.choice((800, 6000))
        rules = rng.sample(RULES, rng.choice((3, 3, 6)))
        names = ["r%d" % i for i in range(len(rules))]
        T = rng.choice((3, 8))
        reg = "%s:%d-%d" % (sim.refs[t][0], s + 1, e)
        args = [x for n, (spec, _) in zip(names, rules) for x in ("-P", n + ":" + spec)]
        run("scan", "-i", sim.bam, "-R", reg, *args, "-T", T, "-o", "s1", "-t", rng.choice((1, 2)))
        D = np.array([sim.depth(t, s, e, **p) for _, p in rules])
        what = "scan %s of %s" % (reg, [r[0] for r in rules])
        check(expand("s1/positions.tsv", "min_depth", s, e) == list(D.min(0)) and expand("s1/positions.tsv", "max_depth", s, e) == list(D.max(0)), what + ": lowest and highest depth")
        check(expand("s1/positions.tsv", "reach_%d" % T, s, e) == list((D >= T).sum(0)), what + ": number of rules reaching %dx" % T)
        nm = lambda col: ",".join(names[i] for i in range(len(names)) if col[i]) or "-"
        check(expand("s1/positions.tsv", "below_%d" % T, s, e, str) == [nm(D[:, x] < T) for x in range(e - s)], what + ": which rules are below")
        ch = (D >= T) != (D[0] >= T)
        check(expand("s1/positions.tsv", "changed_%d" % T, s, e, str) == [nm(ch[:, x]) for x in range(e - s)], what + ": which rules change the answer of the base")
        # each rule on its own
        for i, (spec, p) in enumerate(rules):
            open("p.json", "w").write(run("policy", *flags(spec)).stdout)
            q = run("depth", "-i", sim.bam, "-R", reg, "-a", "-stdout", *flags(spec))
            alone = [int(l.split("\t")[2]) for l in q.stdout.splitlines()]
            check(alone == list(D[i]), what + ": %s alone equals its row in the joint run" % spec)
        ir = {r["rule"]: r for r in table("s1/interval_rules.tsv")}
        check(all(int(ir[n]["sum"]) == D[i].sum() and int(ir[n]["reach_%d" % T]) == (D[i] >= T).sum() and int(ir[n]["min"]) == D[i].min() and int(ir[n]["max"]) == D[i].max()
                  for i, n in enumerate(names)), what + ": sums per rule")
        # pairs equal compare
        a, b = sorted(rng.sample(range(len(rules)), 2))
        run("compare", "-i", sim.bam, "-R", reg, "-A", rules[a][0], "-B", rules[b][0], "-T", T, "-o", "cp")
        c = manifest("cp")["summary"]
        pr = next(r for r in table("s1/pairs.tsv") if (r["rule_A"], r["rule_B"]) == (names[a], names[b]))
        check((int(pr["delta_sum_by_row"]), int(pr["lost_%d" % T]), int(pr["gained_%d" % T])) == (c["delta_sum"], c["lost_%d" % T], c["gained_%d" % T]), what + ": the pair equals compare")
        cmd = pr["compare_command"].split(" -o ")[0] + " -o cmd"
        q = subprocess.run(["sh", "-c", cmd.replace("depthtrace ", BIN + " ", 1)], capture_output=True, text=True)
        check(q.returncode == 0 and manifest("cmd")["summary"]["delta_sum"] == c["delta_sum"], what + ": the listed command reproduces it")
        # another order of the same rules, same base
        perm = names[1:] + names[:1]
        args = [x for n in perm for x in ("-P", n + ":" + rules[names.index(n)][0])]
        run("scan", "-i", sim.bam, "-R", reg, *args, "-base", "r0", "-T", T, "-o", "s2")
        cols = ("start", "end", "min_depth", "max_depth", "reach_%d" % T)
        same = [tuple(r[c] for c in cols) + tuple(frozenset(r[c].split(",")) for c in ("below_%d" % T, "changed_%d" % T)) for r in table("s1/positions.tsv")] == \
            [tuple(r[c] for c in cols) + tuple(frozenset(r[c].split(",")) for c in ("below_%d" % T, "changed_%d" % T)) for r in table("s2/positions.tsv")]
        check(same and open("s1/intervals.tsv").read() == open("s2/intervals.tsv").read(), what + ": the order of the rules changes nothing")
        dep = [(int(r["start"]), int(r["end"])) for r in table("s1/depends_%d.bed" % T)]
        n = (D >= T).sum(0)
        check(sum(y - x for x, y in dep) == ((n > 0) & (n < len(rules))).sum() == manifest("s1")["summary"]["depends_%d" % T], what + ": rule-dependent bases")
        check(run("replay", "-manifest", "s1/manifest.json", "-o", "s1_r").returncode == 0, what + ": replay")
    # -vary: one item at a time from the base; many intervals, gaps, threads
    bed = random_bed(rng, sim.refs, 60)
    write_bed("v.bed", sim.refs, bed)
    outs = []
    for th in (1, 3):
        run("scan", "-i", sim.bam, "-b", "v.bed", "-P", "base:q=1", "-vary", "q=1,20,40", "-vary", "bq=33", "-vary", "s", "-T", "4,9", "-o", "v%d" % th, "-t", th, "-fig", "svg", "-figmax", 2)
        outs.append([open("v%d/%s" % (th, f)).read() for f in ("intervals.tsv", "interval_rules.tsv", "positions.tsv", "changes.tsv", "pairs.tsv", "rules.tsv")])
    check(outs[0] == outs[1], "scan: 1 and 3 threads give the same files")
    # the picture: the base and what every rule counts less or more
    run("scan", "-i", sim.bam, "-R", "chrA:120001-126000", "-P", "base:q=1", "-P", "a:q=40", "-P", "b:q=1,bq=33", "-T", 9, "-fig", "svg", "-figbin", 100, "-o", "vf")
    base = sim.depth(0, 120000, 126000, mapq=1)
    cur = fig_curves("vf/figure.svg", "depth")[("none", "#191919")]
    check(len(cur) == 1 and same_curve(cur[0], base, 120000, 100, 0.02, 0.2), "scan figure: the curve of the base, read from the picture, is its depth")
    for i, p in ((2, dict(mapq=40)), (3, dict(mapq=1, bq=33))):
        want = (base.astype(float) - sim.depth(0, 120000, 126000, **p)).reshape(-1, 100).mean(1)
        got = np.zeros(60)
        for steps in fig_curves("vf/figure.svg", "rule-%d" % i)[("#257de0", "")]:  # polygons: along zero, and back along the difference
            for x, y, v in steps:
                if v < -0.02:
                    got[int((min(x, y) + 50 - 120000) // 100)] = -v
        check(np.abs(got - want).max() < 0.2, "scan figure: what rule %d counts less, read from the picture" % i)
    r = table("v1/rules.tsv")
    check([x["name"] for x in r] == ["base", "q=20", "q=40", "bq=33", "s"] and r[1]["differs_from_base"] == "min_mapq: 1 -> 20", "-vary changes one item of the base, repeats are dropped")
    pol = [dict(mapq=1), dict(mapq=20), dict(mapq=40), dict(mapq=1, bq=33), dict(mapq=1, no_overlap=True)]
    rows = table("v1/interval_rules.tsv")
    ok = True
    for i, (t, s, e) in enumerate(bed):
        for j, p in enumerate(pol):
            d, x = sim.depth(t, s, e, **p), rows[i * 5 + j]
            ok = ok and int(x["sum"]) == d.sum() and int(x["reach_9"]) == (d >= 9).sum()
    check(ok, "scan over %d targets: sums and bases reaching 9x equal the oracle" % len(bed))
    for bad in (["-P", "q=30"], ["-P", "a:q=30", "-P", "a:q=20"], ["-P", "default", "-P", "zz=1"], ["-P", "default", "-P", "s", "-base", "nope"]):
        p = run("scan", "-i", sim.bam, "-R", "chrA:1-100", *bad, "-o", "bad", ok=None)
        check(p.returncode == 2 and "错误" in p.stderr, "scan refuses %s" % bad)


def flags(spec):
    out = []
    for kv in spec.split(","):
        if kv == "default":
            continue
        k, _, v = kv.partition("=")
        out += ["-s=" + v] if k == "s" and v else ["-" + k] + ([v] if v else [])
    return out


# ---------------------------------------------------------------- cohort
def cohort_case(d, refs, depth, name, n=1000, m5=None):
    """a sample whose reads give every base of [100, n) the depth asked for"""
    recs = []
    for t, dep in enumerate(depth):
        for i in range(dep):
            r = mincase.rec(100, "r%d_%d" % (t, i), 60, n=500, ref=t)
            recs.append(r)
    path = os.path.join(d, name + ".bam")
    simbam.write_bam(path, refs, recs, rgs=[("g", name)])
    simbam.write_bai(path + ".bai", refs, recs)
    return path


def cohort(tmp, sim):
    two = [("chr1", 1000), ("chr2", 1000)]
    paths = [cohort_case(".", two, (30, 30), "good"), cohort_case(".", two, (30, 5), "low"), cohort_case(".", two[:1], (30,), "missing")]
    open("t.bed", "w").write("chr1\t100\t600\texon1\nchr2\t100\t600\texon2\n")
    run("cohort", *paths, "-b", "t.bed", "-T", 20, "-o", "co")
    t = {r["name"]: r for r in table("co/targets.tsv")}
    check((t["exon2"]["n_samples"], t["exon2"]["n_NA"], t["exon2"]["n_low"], t["exon2"]["low_freq"], t["exon2"]["low_fraction"], t["exon2"]["low_samples"]) == ("2", "1", "1", "0.5000", "1/2", "low"),
          "two samples with the reference, one of them low: frequency 1/2")
    check(t["exon1"]["low_fraction"] == "0/3", "exon1 is low in none of three")
    for f in ("matrix_mean.tsv", "matrix_reach_20.tsv"):
        r = {x["name"]: x for x in table("co/" + f)}["exon2"]
        check(list(r.values())[-1] == "NA" and "NA" not in list(r.values())[-3:-1], "%s: NA for the sample without the reference (%s)" % (f, list(r.values())[-3:]))
    check([r["name"] for r in table("co/recurrent.tsv")] == ["exon2"], "recurrent.tsv lists exon2 only")
    check(run("replay", "-manifest", "co/manifest.json", "-o", "co_r").returncode == 0, "cohort replays")
    # another assembly: same name, other length (or M5) is NA, with a note
    odd = cohort_case(".", [("chr1", 1000), ("chr2", 1200)], (30, 1), "odd")
    p = run("cohort", *paths, odd, "-b", "t.bed", "-T", 20, "-o", "od")
    t = {r["name"]: r for r in table("od/targets.tsv")}
    check(t["exon2"]["low_fraction"] == "1/2" and t["exon1"]["low_fraction"] == "0/4" and "参考版本可能不一致" in p.stderr, "a reference of another length counts as missing, with a note")
    # sheet with batches, relative paths; a broken file
    open("sheet.tsv", "w").write("sample\tbatch\tpath\nG\tb1\tgood.bam\nL\tb1\tlow.bam\nM\tb2\tmissing.bam\n")
    run("cohort", "-l", "sheet.tsv", "-b", "t.bed", "-T", 20, "-o", "sh", "-fig", "svg,pdf")
    b = {(r["name"], r["batch"]): (r["n_samples"], r["n_low"], r["low_freq"]) for r in table("sh/targets_by_batch.tsv")}
    check(b[("exon2", "b1")] == ("2", "1", "0.5000") and b[("exon2", "b2")] == ("0", "0", "NA"), "frequencies by batch")
    run("cohort", "-l", "sheet.tsv", "-batch", "b1", "-b", "t.bed", "-T", 20, "-o", "b1")
    check(manifest("b1")["summary"]["samples"] == 2, "-batch keeps the samples of the batch")
    svg_text("sh/heatmap.svg")
    open("broken.bam", "wb").write(open("good.bam", "rb").read()[:300])
    p = run("cohort", "good.bam", "broken.bam", "-b", "t.bed", "-T", 20, "-o", "br", ok=None)
    check(p.returncode == 1 and {r["name"]: r["low_fraction"] for r in table("br/targets.tsv")}["exon1"] == "0/1", "an unreadable sample is NA, reported, exit 1")
    # simulated samples against the oracle
    rng = random.Random(8)
    names, sims = [], []
    for i in range(5):
        refs = sim.refs if i != 3 else sim.refs[:1]
        recs = [r for r in sim.recs if 0 <= r.ref < len(refs) and rng.random() < (0.9, 0.7, 0.5, 0.8, 0.15)[i]]
        for r in recs:
            r.next_ref = r.next_ref if r.next_ref < len(refs) else -1
        path = "c%d.bam" % i
        simbam.write_bam(path, refs, recs, rgs=[("g", "C%d" % i)], level=1, seed=1)
        simbam.write_bai(path + ".bai", refs, recs) if max(l for _, l in refs) < 1 << 29 else simbam.write_csi(path + ".csi", refs, recs, 14, 6)
        names.append(path)
        sims.append((refs, Oracle(refs, recs)))
    bed = random_bed(rng, sim.refs, 40)
    write_bed("c.bed", sim.refs, bed)
    outs = []
    for th in (1, 3):
        run("cohort", *names, "-b", "c.bed", "-A", "q=20,s", "-T", "6,2", "-F", 0.8, "-t", th, "-o", "cc%d" % th)
        outs.append([open("cc%d/%s" % (th, f)).read() for f in ("samples.tsv", "targets.tsv", "matrix_mean.tsv", "matrix_reach_6.tsv", "matrix_reach_2.tsv")])
    check(outs[0] == outs[1], "cohort: 1 and 3 threads give the same files")
    mean, reach, tg = table("cc1/matrix_mean.tsv"), table("cc1/matrix_reach_6.tsv"), table("cc1/targets.tsv")
    ok = okl = True
    page = json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>', open("cc1/cohort.html").read(), re.S).group(1))
    pr = np.frombuffer(base64.b64decode(page["reach"]), dtype="<u4").reshape(5, len(bed))
    pm = np.frombuffer(base64.b64decode(page["mean"]), dtype="<f4").reshape(5, len(bed))
    okp = True
    for i, (t, s, e) in enumerate(bed):
        low = n = 0
        for k, (refs, o) in enumerate(sims):
            col = list(mean[i].keys())[6 + k]
            if t >= len(refs):
                ok = ok and mean[i][col] == reach[i][col] == "NA"
                okp = okp and pr[k, i] == 0xFFFFFFFF
                continue
            d = o.depth(t, s, e, mapq=20, no_overlap=True)
            r = (d >= 6).sum()
            n += 1
            low += r / (e - s) < 0.8 - 1e-9
            ok = ok and abs(float(mean[i][col]) - d.mean()) < 0.00501 and abs(float(reach[i][col]) - 100 * r / (e - s)) < 0.00501
            okp = okp and pr[k, i] == r and abs(pm[k, i] - d.mean()) < 1e-3
        okl = okl and (tg[i]["n_low"], tg[i]["n_samples"]) == (str(low), str(n))
    check(ok, "cohort matrices equal the oracle (%d targets x 5 samples)" % len(bed))
    check(okl, "low counts equal the oracle")
    check(okp, "cohort.html holds the same numbers")
    s = table("cc1/samples.tsv")
    check(s[0]["path"] == "c4.bam" and float(s[0]["z_depth"]) < -2, "the thinned sample ranks first (%s)" % s[0]["outlier_score"])


# ---------------------------------------------------------------- mate overlap: the definition
def mate_definition(tmp, sim):
    """The two pairs of the report: the end met first has a 9-bp deletion that
    the other end covers. Counted once per template, the position has depth 1
    here (samtools depth -s gives 0: it drops the overlap of the second end by
    position range, not by counted bases)."""
    r1 = mincase.rec(100, "p", 60, 99, cigar=[(60, "M"), (9, "D"), (40, "M")], mate=120, tlen=129)
    r2 = mincase.rec(120, "p", 60, 147, cigar=[(100, "M")], mate=100, tlen=-129)
    mincase.write("ov.bam", [r1, r2])
    depth = lambda *a: [int(l.split("\t")[2]) for l in run("depth", "-i", "ov.bam", "-R", "c:101-230", "-a", "-stdout", *a).stdout.splitlines()]
    once, twice, dele = depth("-s"), depth(), depth("-s", "-J")
    check(once == [1] * 120 + [0] * 10, "-s: every base covered by the template has depth 1, the first end's deletion too")
    check(twice[20:60] == [2] * 40 and twice[60:69] == [1] * 9 and twice[69:109] == [2] * 40, "without -s both ends count; the deletion has only the second end")
    check(dele == once, "-s -J: the deletion of the first end counts, the second end is not added")
    run("compare", "-i", "ov.bam", "-R", "c:101-230", "-A", "default", "-B", "s", "-o", "ovc")
    s = manifest("ovc")["summary"]
    check(s["delta_sum"] == 80 and s["counting_overlap_bases"] == 80, "compare books 80 overlapping bases, not 89")
    check(manifest("ovc")["tool"]["counting_contract"] == "deptrace-counting/3", "the counting contract is unchanged")


# ---------------------------------------------------------------- two BAMs of the same reads
def clone(r, **kw):
    q = simbam.Rec(kw.get("ref", r.ref), kw.get("pos", r.pos), kw.get("name", r.name), kw.get("flag", r.flag), kw.get("mapq", r.mapq), kw.get("cigar", r.cigar),
                   r.next_ref, r.next_pos, r.tlen, r.use_cg)
    q.lseq = r.lseq
    q.tags, q.qual = kw.get("tags", r.tags), kw.get("qual", r.qual)
    return q


def write_pair_bam(path, refs, recs, rgs=None):
    order = {id(r): i for i, r in enumerate(recs)}
    recs = sorted(recs, key=lambda r: (r.ref if r.ref >= 0 else 1 << 30, r.pos, order[id(r)]))
    simbam.write_bam(path, refs, recs, rgs=rgs, level=1, seed=3)
    simbam.write_bai(path + ".bai", refs, [r for r in recs])
    return recs


def bamdiff(tmp, sim):
    # the file against itself (and a recompressed copy): no difference
    run("bamdiff", "-1", sim.bam, "-2", os.path.join(DATA, "A_csi.bam"), "-R", "chrA:100001-160000", "-A", "s,q=10", "-T", "5,10", "-o", "self")
    s = manifest("self")["summary"]
    check(s["delta_sum"] == 0 and s["classes"] == {} and s["records_same"] == s["records_1"] == s["records_2"] > 1000 and s["lost_5"] == s["gained_5"] == 0, "the same reads in two files: no difference")
    check(table("self/reads.tsv") == [] and {r[3] for r in (l.split("\t") for l in open("self/delta.bedGraph")) if len(r) == 4} == {"0\n"}, "no reads listed, delta 0 everywhere")
    # a hand-made pair of files: every class once
    two = [("c1", 20000), ("c2", 20000)]
    R = lambda pos, name, mq=60, flag=0, ref=0, cigar=None, **k: mincase.rec(pos, name, mq, flag, ref=ref, cigar=cigar, **k)
    base = [R(100 + 50 * i, "same%d" % i) for i in range(20)]
    one = base + [R(3000, "shift"), R(3100, "cig"), R(3200, "mq"), R(3300, "gone"), R(3400, "off"), R(3500, "unmap"), R(3600, "strand"),
                  R(3700, "dup"), R(3750, "dup"), R(3900, "extra"), R(4000, "far"),
                  R(5000, "pp", flag=99, mate=5050, tlen=150), R(5050, "pp", flag=147, mate=5000, tlen=-150)]
    u = simbam.Rec(-1, -1, "unmap", 4, 0, [])
    u.tags, u.qual = [], None
    two_ = base + [R(3007, "shift"), R(3100, "cig", cigar=[(60, "M"), (5, "D"), (40, "M")]), R(3200, "mq", mq=5), R(15000, "off", ref=1), u, R(3600, "strand", flag=16),
                   R(3700, "dup"), R(3760, "dup"), R(3900, "extra"), R(9000, "extra", flag=2048, cigar=[(60, "H"), (40, "M")]), R(4000, "far"), R(3950, "new"),
                   R(5020, "pp", flag=99, mate=5050, tlen=130), R(5050, "pp", flag=147, mate=5020, tlen=-130)]
    write_pair_bam("one.bam", two, one)
    write_pair_bam("two.bam", two, two_)
    run("bamdiff", "one.bam", "two.bam", "-R", "c1", "-A", "s,q=20", "-T", "1", "-o", "d", "-fig", "svg")
    rows = {(r["qname"], r["read_end"], r["type"]): r for r in table("d/reads.tsv")}
    cls = {k[0]: r["class"] for k, r in rows.items() if k[2] == "primary" and k[0] != "pp"}
    want = dict(shift="moved", cig="realigned", mq="filter_changed", gone="only_in_1", off="moved", unmap="unmapped_in_2", strand=None, dup="moved", new="only_in_2")
    check(rows[("shift", "0", "primary")]["locus_1"] == "c1:3001-3100" and rows[("shift", "0", "primary")]["locus_2"] == "c1:3008-3107" and rows[("shift", "0", "primary")]["shift"] == "7", "a read shifted by 7 bp is located in both files")
    check(rows[("off", "0", "primary")]["locus_2"] == "c2:15001-15100" and "区域之外" in rows[("off", "0", "primary")]["note"], "a read moved to another reference is found by the search of the file")
    check(rows[("mq", "0", "primary")]["status_1"] == "pass" and rows[("mq", "0", "primary")]["status_2"] == "mapq" and rows[("mq", "0", "primary")]["bases_2"] == "0", "same alignment, MAPQ below the threshold in one file only")
    check(all(cls.get(k) == v for k, v in want.items() if v), "classes: %s" % cls)
    check(rows[("strand", "0", "primary")]["class"] == "moved" and rows[("strand", "0", "primary")]["delta"] == "0", "the other strand at the same place is a move without a change in depth")
    check(rows[("extra", "0", "supplementary")]["class"] == "extra_alignment", "a supplementary alignment in one file only")
    pp = [rows[("pp", e, "primary")] for e in "12"]
    check(pp[0]["class"] == "moved" and pp[1]["class"] == "mate_changed" and pp[1]["status_1"] == pp[1]["status_2"] == "pass", "the end that stays counts other bases because its mate moved")
    s = manifest("d")["summary"]
    cl = table("d/classes.tsv")
    check(sum(int(r["delta"]) for r in cl) == s["delta_sum"] == s["sum_1"] - s["sum_2"], "the classes add up to the difference in depth (%d)" % s["delta_sum"])
    ex = lambda recs: Oracle(two, sorted([r for r in recs if r.ref >= 0], key=lambda r: (r.ref, r.pos))).depth(0, 0, 20000, no_overlap=True, mapq=20)
    d1, d2 = ex(one), ex(two_)
    check(s["sum_1"] == d1.sum() and s["sum_2"] == d2.sum() and s["lost_1"] == ((d1 >= 1) & (d2 < 1)).sum() and s["gained_1"] == ((d2 >= 1) & (d1 < 1)).sum(), "depth of both files equals the oracle")
    check(run("replay", "-manifest", "d/manifest.json", "-o", "d_r").returncode == 0, "bamdiff replays")
    run("bamdiff", "one.bam", "two.bam", "-R", "c1", "-A", "s,q=20", "-search", "region", "-o", "dr")
    rr = {r["qname"]: r["class"] for r in table("dr/reads.tsv") if r["type"] == "primary"}
    check(rr["off"] == rr["gone"] == "not_in_region", "-search region does not look further, and says so")
    # several candidates: listed, not guessed
    write_pair_bam("am1.bam", two, base + [R(6000, "twin"), R(6500, "twin")])
    write_pair_bam("am2.bam", two, base + [R(6010, "twin"), R(6520, "twin")])
    run("bamdiff", "am1.bam", "am2.bam", "-R", "c1", "-o", "am")
    a = table("am/reads.tsv")
    check(len(a) == 4 and {r["class"] for r in a} == {"ambiguous"} and all("主比对" in r["note"] for r in a), "several alignments of one name and end: ambiguous, all listed")
    # with read groups in both files the same names are told apart
    tag = lambda r, g: clone(r, tags=[("RG", "Z", g)])
    rg = [("x", "S"), ("y", "S")]
    write_pair_bam("g1.bam", two, [tag(R(6000, "twin"), "x"), tag(R(6500, "twin"), "y")], rg)
    write_pair_bam("g2.bam", two, [tag(R(6010, "twin"), "x"), tag(R(6520, "twin"), "y")], rg)
    run("bamdiff", "g1.bam", "g2.bam", "-R", "c1", "-o", "g")
    check([(r["class"], r["read_group"], r["shift"]) for r in table("g/reads.tsv")] == [("moved", "x", "10"), ("moved", "y", "20")], "read groups tell equal names apart")
    # different references are refused
    write_pair_bam("len.bam", [("c1", 21000), ("c2", 20000)], base)
    p = run("bamdiff", "one.bam", "len.bam", "-R", "c1:1-1000", "-o", "x", ok=None)
    check(p.returncode == 2 and "参考不一致" in p.stderr and not os.path.exists("x"), "a reference of another length is refused")
    write_pair_bam("nam.bam", [("other", 20000), ("c2", 20000)], base)
    p = run("bamdiff", "one.bam", "nam.bam", "-R", "c1:1-1000", "-o", "x", ok=None)
    check(p.returncode == 2 and "没有参考序列 c1" in p.stderr, "a missing reference is refused")
    m5_bam("m1.bam", base, "a" * 32)
    m5_bam("m2.bam", base, "b" * 32)
    m5_bam("m3.bam", base, "A" * 32)
    p = run("bamdiff", "m1.bam", "m2.bam", "-R", "c1:1-1000", "-o", "x", ok=None)
    check(p.returncode == 2 and "M5" in p.stderr, "different M5 under the same name and length are refused")
    check(run("bamdiff", "m1.bam", "m3.bam", "-R", "c1:1-1000", "-o", "y").returncode == 0, "equal M5 pass (case does not matter)")
    # a perturbed copy of the large simulation, against the oracle
    rng = random.Random(77)
    new = []
    for r in sim.recs:
        x = rng.random()
        if r.ref < 0 or r.flag & 4 or x > 0.12:
            new.append(r)
        elif x < 0.03:
            new.append(clone(r, pos=max(0, min(r.pos + rng.randrange(-40, 41), sim.refs[r.ref][1] - max(1, r.rend - r.pos)))))
        elif x < 0.05:
            new.append(clone(r, mapq=rng.choice((0, 5, 60))))
        elif x < 0.07:
            new.append(clone(r, flag=r.flag ^ 0x400))
        elif x < 0.09:
            continue
        elif x < 0.10:
            new.append(clone(r, qual="*"))
        else:
            t = rng.randrange(len(sim.refs))
            if sim.refs[t][1] > 60000 + (r.rend - r.pos):
                new.append(clone(r, ref=t, pos=rng.randrange(sim.refs[t][1] - (r.rend - r.pos))))
    new = write_pair_bam("pert.bam", sim.refs, new)
    o2 = Oracle(sim.refs, new)
    for k in range(4):
        bed = random_bed(rng, sim.refs, rng.choice((2, 30)), maxlen=30000)
        write_bed("p.bed", sim.refs, bed)
        spec, p = rng.choice(RULES)
        T = rng.choice((2, 6))
        outs = []
        for th in (1, 3):
            run("bamdiff", "-1", sim.bam, "-2", "pert.bam", "-b", "p.bed", "-A", spec, "-T", T, "-t", th, "-o", "p%d" % th)
            outs.append([open("p%d/%s" % (th, f)).read() for f in ("intervals.tsv", "classes.tsv", "reads.tsv", "delta.bedGraph", "threshold_%d.bed" % T)])
        check(outs[0] == outs[1], "bamdiff %s: 1 and 3 threads give the same files" % spec)
        rows = table("p1/intervals.tsv")
        ok = okc = True
        for (t, s, e), r in zip(bed, rows):
            a, b = sim.depth(t, s, e, **p), o2.depth(t, s, e, **p)
            ok = ok and (int(r["sum_1"]), int(r["sum_2"]), int(r["lost_%d" % T]), int(r["gained_%d" % T])) == (a.sum(), b.sum(), ((a >= T) & (b < T)).sum(), ((b >= T) & (a < T)).sum())
            okc = okc and sum(int(r[c]) for c in ("moved", "realigned", "filter_changed", "mate_changed", "extra_alignment", "unmapped_in_1", "unmapped_in_2", "only_in_1", "only_in_2", "not_in_region", "ambiguous")) == int(r["delta_sum"])
        check(ok, "bamdiff %s: sums and threshold changes of %d intervals equal the oracle" % (spec, len(bed)))
        check(okc, "bamdiff %s: in every interval the classes add up to the difference" % spec)


def m5_bam(path, recs, m5):
    """two references with an M5 tag on c1"""
    import struct
    refs = [("c1", 20000), ("c2", 20000)]
    simbam.write_bam(path, refs, recs, rgs=[("g", "S")])
    import gzip
    raw = gzip.decompress(open(path, "rb").read())
    n = struct.unpack("<i", raw[4:8])[0]
    text = raw[8:8 + n].replace(b"SN:c1\tLN:20000", b"SN:c1\tLN:20000\tM5:" + m5.encode())
    w = simbam.BgzfWriter(path)
    w.write(raw[:4] + struct.pack("<i", len(text)) + text + raw[8 + n:])
    w.close()
    p = run("index", path)


TESTS = [totals_and_flips, scenario, figure, scan, cohort, mate_definition, bamdiff]


def main():
    want = [a for a in sys.argv[3:] if not a.startswith("-")]
    sim = Sim("A", "A_bai.bam")
    policy_ok(sim)
    for f in TESTS:
        if want and f.__name__ not in want:
            continue
        tmp = tempfile.mkdtemp(prefix="feat_")
        os.chdir(tmp)
        n = checks
        try:
            f(tmp, sim)
        finally:
            os.chdir("/")
            shutil.rmtree(tmp)
        print("%-18s %d checks" % (f.__name__, checks - n), flush=True)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
