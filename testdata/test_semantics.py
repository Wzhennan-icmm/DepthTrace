#!/usr/bin/env python3
"""Fixed semantic examples of the counting contract (depthtrace-counting/3).

usage: test_semantics.py BIN

Every expectation here is written by hand (or, for the high-depth cases,
by sorting the per-base depths with NumPy); none comes from depthtrace or the
oracle. Cases: the roadmap's minimal attribution example, depths around
and above 65,535, MAPQ 255, unknown identity, mates in several read groups,
CIGAR D/N, region boundaries, non-nested policies that cancel, NA versus 0,
the mate overlap moving between mates (eligibility, CIGAR D, base quality),
base-quality thresholds and missing qualities, inclusive thresholds, the
de rounding tolerance, required flags, mates across task boundaries and
inconsistent mate information.
"""
import json, os, re, subprocess, sys, tempfile, time, urllib.request
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402

BIN = sys.argv[1]
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
    print(("ok   " if ok else "FAIL ") + msg, flush=True)


def run(*args):
    return subprocess.run([BIN] + list(args), capture_output=True, text=True)


def M(n):
    return [(n, "M")]


def rec(ref, pos, name, cigar, mapq=60, flag=0, tags=None, mate=(-1, -1), qual=None):
    r = simbam.Rec(ref, pos, name, flag, mapq, cigar, next_ref=mate[0], next_pos=mate[1])
    r.tags = tags if tags is not None else [("NM", "C", 0), ("RG", "Z", "grp1")]
    r.qual = qual
    return r


def reasons4(out):
    """(kind, reasons) -> (records, bases, plus, minus) of the whole run."""
    return {(r["kind"], r["reasons"]): (int(r["records"]), int(r["bases"]), int(r["plus"]), int(r["minus"]))
            for r in tsv(os.path.join(out, "reasons.tsv"))}


def compare(bam, region, a, b, out, *extra):
    p = run("compare", "-i", bam, "-R", region, "-A", a, "-B", b, "-o", out, "-tracks", "all", "-gz", "no", "-evidence", *extra)
    return p


def write(path, refs, recs, rgs=None):
    recs = sorted(recs, key=lambda r: (r.ref, r.pos))
    simbam.write_bam(path, refs, recs, rgs=rgs)
    simbam.write_bai(path + ".bai", refs, recs)


def depth_a(bam, region, *extra):
    p = run("depth", "-i", bam, "-R", region, "-a", "-stdout", *extra)
    return np.array([int(l.split("\t")[2]) for l in p.stdout.splitlines() if not l.startswith("#")]), p.stderr


def bedgraph(path, chrom, s, e):
    a = np.zeros(e - s, dtype=np.int64)
    for line in open(path):
        if line.startswith("track"):
            continue
        c, x, y, v = line.split("\t")
        x, y = int(x), int(y)
        if c == chrom and y > s and x < e:
            a[max(x, s) - s:min(y, e) - s] = int(v)
    return a


def tsv(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("# ")]
    hdr = lines[0]
    hdr[0] = hdr[0].lstrip("#")
    return [dict(zip(hdr, r)) for r in lines[1:]]


def nearest(v, p):
    s = np.sort(v)
    return int(s[max(int(np.ceil(p * len(s))), 1) - 1])


def main():
    tmp = tempfile.mkdtemp(prefix="sem_")
    # ------------------------------------------------------------ 1. roadmap example
    refs = [("chrT", 1000)]
    bam = os.path.join(tmp, "roadmap.bam")
    write(bam, refs, [rec(0, 0, "kept1", M(10)), rec(0, 5, "kept2", M(5)), rec(0, 0, "low_only", M(6), mapq=10),
                      rec(0, 5, "supp_only", M(5), flag=0x800), rec(0, 3, "both", M(4), mapq=10, flag=0x800)])
    out = os.path.join(tmp, "roadmap")
    p = run("compare", "-i", bam, "-R", "chrT:1-10", "-A", "default", "-B", "q=30,x=3844", "-T", "3", "-o", out, "-tracks", "all",
            "-gz", "no", "-evidence")
    check(p.returncode == 0, "roadmap example runs")
    A = bedgraph(os.path.join(out, "depth_A.bedGraph"), "chrT", 0, 10)
    B = bedgraph(os.path.join(out, "depth_B.bedGraph"), "chrT", 0, 10)
    check(A.tolist() == [2, 2, 2, 3, 3, 5, 4, 3, 3, 3], "A = 2 2 2 3 3 5 4 3 3 3")
    check(B.tolist() == [1, 1, 1, 1, 1, 2, 2, 2, 2, 2], "B = 1 1 1 1 1 2 2 2 2 2")
    iv = tsv(os.path.join(out, "intervals.tsv"))[0]
    check((iv["A_sum"], iv["B_sum"], iv["delta_sum"], iv["A_mean"], iv["B_mean"]) == ("30", "15", "15", "3.000", "1.500"),
          "A=30, B=15, lost read-bases=15, mean 3.0x -> 1.5x")
    check(iv["lost_3"] == "7" and iv["gained_3"] == "0", "7 bases cross below 3x")
    rs = {(r["kind"], r["reasons"]): (int(r["records"]), int(r["bases"])) for r in tsv(os.path.join(out, "reasons.tsv"))}
    check(rs.get(("A_only", "mapq")) == (1, 6) and rs.get(("A_only", "supplementary")) == (1, 5)
          and rs.get(("A_only", "supplementary+mapq")) == (1, 4), "exclusive combinations 6 + 5 + 4 = 15")
    check(rs.get(("A_only_any", "mapq")) == (2, 10) and rs.get(("A_only_any", "supplementary")) == (2, 9),
          "single-condition totals 10 and 9 (overlap of 4, not additive)")
    ev = tsv(os.path.join(out, "evidence.tsv"))
    check(sorted(r["qname"] for r in ev) == ["both", "low_only", "supp_only"], "evidence lists the 3 excluded records")
    # ------------------------------------------------------------ 2. high depth
    refs = [("chrH", 2000), ("chrF1", 400), ("chrF2", 400), ("chrF3", 400), ("chrF4", 400)]
    recs = [rec(0, i % 500, "h%d" % i, M(300), tags=[]) for i in range(120_000)]
    flat = {1: 65_534, 2: 65_535, 3: 65_536, 4: 100_000}
    for t, n in flat.items():
        recs += [rec(t, 100, "f%d_%d" % (t, i), M(50), tags=[]) for i in range(n)]
    bam = os.path.join(tmp, "high.bam")
    write(bam, refs, recs)
    starts = np.array([i % 500 for i in range(120_000)])
    cnt = np.bincount(starts, minlength=2001)
    diff = np.zeros(2001, dtype=np.int64)
    diff[:500] += cnt[:500]
    diff[300:800] -= cnt[:500]
    ramp = np.cumsum(diff)[:2000]
    check(ramp.max() > 65_535 and ramp[ramp > 0].min() < 65_535, "ramp crosses 65,535 (max %d)" % ramp.max())
    # through the viewer API: exact region statistics
    port = 8833
    g = subprocess.Popen([BIN, "gui", "-no-browser", "-p", str(port), "-t", "3", bam], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    try:
        tok = None
        for _ in range(100):
            m = re.search(r"token=([0-9a-f]+)", g.stdout.readline())
            if m:
                tok = m.group(1)
                break
        time.sleep(0.3)

        def api(path, body=None):
            req = urllib.request.Request("http://127.0.0.1:%d%s" % (port, path), headers={"X-Token": tok, "Content-Type": "application/json"},
                                         data=None if body is None else json.dumps(body).encode())
            return json.loads(urllib.request.urlopen(req).read())
        fid = api("/api/info")["files"][0]["id"]

        def stats(chrom, s, e):
            job = api("/api/depth", {"files": [fid], "mode": "region", "chrom": chrom, "start": s, "end": e, "bin": 1, "px": 1000,
                                     "filter": {"excl": 1796}, "slot": "t"})["job"]
            while True:
                j = api("/api/job?id=%s&wait=5000" % job)
                if j["state"] == "done":
                    return j["result"]["tracks"][0]["stats"], j["result"].get("cached", False)
        for cold in (True, False):
            st, cached = stats("chrH", 0, 2000)
            exp = dict(median=nearest(ramp, .5), p10=nearest(ramp, .1), p90=nearest(ramp, .9), max=int(ramp.max()), min=int(ramp.min()))
            got = dict(median=int(st["median"]), p10=int(st["p10"]), p90=int(st["p90"]), max=st["max"], min=st["min"])
            sd = float(np.sqrt(max(0.0, (ramp.astype(float) ** 2).mean() - ramp.mean() ** 2)))
            check(got == exp and abs(st["sd"] - sd) < 1e-6 * max(sd, 1) and cached == (not cold),
                  "ramp stats exact above 65,535 (%s): %s" % ("cold" if cold else "cached", got))
        for t, n in flat.items():
            st, _ = stats(refs[t][0], 100, 150)
            check((st["median"], st["p10"], st["p90"], st["max"], st["min"], st["sd"]) == (n, n, n, n, n, 0),
                  "flat %d x: median, P10, P90, max = %d, SD 0" % (n, n))
            st, _ = stats(refs[t][0], 0, 400)
            v = np.zeros(400, dtype=np.int64)
            v[100:150] = n
            check(st["p90"] == nearest(v, .9) and st["max"] == n and abs(st["thresholds"][0]["pct"] - 12.5) < 1e-9,
                  "flat %d x in 400 bp: P90 %d, coverage 12.5%%" % (n, nearest(v, .9)))
    finally:
        g.terminate()
        g.wait()
    # compare: independent quantiles of A and B, thread independence
    outs = []
    for th in ("1", "3"):
        out = os.path.join(tmp, "high_t" + th)
        p = run("compare", "-i", bam, "-R", "chrH,chrF4:101-150", "-A", "default", "-B", "default", "-o", out, "-t", th, "-tracks", "none")
        outs.append(open(os.path.join(out, "intervals.tsv")).read())
    rows = tsv(os.path.join(tmp, "high_t1", "intervals.tsv"))
    check(int(rows[0]["A_median"]) == nearest(ramp, .5) and int(rows[0]["A_p90"]) == nearest(ramp, .9)
          and rows[1]["A_median"] == "100000" and rows[1]["B_max"] == "100000", "compare quantiles exact above 65,535")
    check(outs[0] == outs[1], "compare intervals identical with 1 and 3 threads")
    # ------------------------------------------------------------ 3. MAPQ 255
    refs = [("chrM", 1000)]
    bam = os.path.join(tmp, "mq.bam")
    write(bam, refs, [rec(0, 0, "a%d" % i, M(100), mapq=q) for q in (255, 60, 5) for i in range(10)])
    d, err = depth_a(bam, "chrM:1-100", "-q", "10")
    check(set(d) == {20} and "10 条 reads 的 MAPQ=255" in err and "保留" in err, "MAPQ 255 kept by default with -q 10, reported")
    d, err = depth_a(bam, "chrM:1-100", "-q", "10", "-mapq255", "drop")
    check(set(d) == {10} and "10 条 reads 的 MAPQ=255" in err and "去除" in err, "-mapq255 drop removes them, reported")
    d, err = depth_a(bam, "chrM:1-100")
    check(set(d) == {30} and "MAPQ=255" not in err, "no MAPQ threshold: 255 is not special")
    out = os.path.join(tmp, "mq")
    run("compare", "-i", bam, "-R", "chrM:1-100", "-A", "q=10", "-B", "q=10,mapq255=drop", "-o", out)
    rs = {(r["kind"], r["reasons"]): (int(r["records"]), int(r["bases"])) for r in tsv(os.path.join(out, "reasons.tsv"))}
    man = json.load(open(os.path.join(out, "manifest.json")))
    check(rs.get(("A_only", "mapq255")) == (10, 1000) and man["counts"]["A_mapq255"] == 10 and man["counts"]["B_mapq255"] == 10,
          "compare: mapq255 reason and counts in the manifest")
    check(man["policies"]["B"]["mapq255"] == "drop" and man["policies"]["A"]["mapq255"] == "keep"
          and man["policies"]["A"]["exclude_flags"] == 1796, "manifest stores complete policies with defaults")
    # ------------------------------------------------------------ 4. unknown identity
    refs = [("chrI", 1000)]
    bam = os.path.join(tmp, "id.bam")
    write(bam, refs, [rec(0, 0, "n%d" % i, M(100)) for i in range(10)] +
          [rec(0, 0, "u%d" % i, M(100), tags=[("RG", "Z", "grp1")]) for i in range(10)])
    d, err = depth_a(bam, "chrI:1-100", "-minid", "0.9")
    check(set(d) == {20} and "10 条 reads 没有 NM" in err and "保留" in err, "unknown identity kept and reported")
    d, err = depth_a(bam, "chrI:1-100", "-minid", "0.9", "-noid", "drop")
    check(set(d) == {10} and "10 条 reads 没有 NM" in err and "去除" in err, "-noid drop removes them, reported")
    # ------------------------------------------------------------ 5. mates in two read groups
    refs = [("chrP", 2000)]
    P1, P2 = 0x1 | 0x2 | 0x40 | 0x20, 0x1 | 0x2 | 0x80 | 0x10

    def rg(n):
        return [("NM", "C", 0), ("RG", "Z", n)]
    recs = [rec(0, 100, "p1", M(100), flag=P1, tags=rg("rgA"), mate=(0, 150)),
            rec(0, 150, "p1", M(100), flag=P2, tags=rg("rgA"), mate=(0, 100)),
            rec(0, 120, "p1", M(100), flag=P1, tags=rg("rgB"), mate=(0, 170)),
            rec(0, 170, "p1", M(100), flag=P2, tags=rg("rgB"), mate=(0, 120)),
            rec(0, 400, "q1", M(100), flag=P1, tags=rg("rgA"), mate=(0, 450)),
            rec(0, 450, "q1", M(100), flag=P2, tags=rg("rgA"), mate=(0, 999))]  # does not point back
    bam = os.path.join(tmp, "rg.bam")
    write(bam, refs, recs, rgs=[("rgA", "S1"), ("rgB", "S1")])
    plain = np.zeros(2000, dtype=np.int64)
    for r in recs:
        plain[r.pos:r.pos + 100] += 1
    once = plain.copy()
    once[150:200] -= 1  # rgA pair
    once[170:220] -= 1  # rgB pair; q1 is not a pair (mate position differs)
    d, _ = depth_a(bam, "chrP:1-2000")
    check(np.array_equal(d, plain), "mates: plain depth")
    d, _ = depth_a(bam, "chrP:1-2000", "-s")
    check(np.array_equal(d, once), "mates: -s subtracts each pair's overlap within its read group only")
    out = os.path.join(tmp, "rgcmp")
    run("compare", "-i", bam, "-R", "chrP:1-2000", "-A", "s", "-B", "default", "-o", out, "-tracks", "all", "-gz", "no")
    dl = bedgraph(os.path.join(out, "depth_delta.bedGraph"), "chrP", 0, 2000)
    cnt = bedgraph(os.path.join(out, "depth_counting.bedGraph"), "chrP", 0, 2000)
    iv = tsv(os.path.join(out, "intervals.tsv"))[0]
    check(np.array_equal(dl, once - plain) and np.array_equal(cnt, once - plain) and iv["counting_overlap_bases"] == "-100",
          "compare: mate overlaps are a counting difference of -100 read-bases")
    # ------------------------------------------------------------ 6. CIGAR D and N
    refs = [("chrC", 1000)]
    bam = os.path.join(tmp, "cig.bam")
    write(bam, refs, [rec(0, 10, "c", [(5, "M"), (3, "D"), (4, "M"), (100, "N"), (6, "M")])])
    exp = np.zeros(200, dtype=np.int64)
    exp[10:15] = 1
    exp[18:22] = 1
    exp[122:128] = 1
    d, _ = depth_a(bam, "chrC:1-200")
    check(np.array_equal(d, exp), "CIGAR: M counts, D and N do not")
    exp[15:18] = 1
    d, _ = depth_a(bam, "chrC:1-200", "-J")
    check(np.array_equal(d, exp), "CIGAR -J: D counts, N never")
    # ------------------------------------------------------------ 7. boundaries
    refs = [("chrE", 300)]
    bam = os.path.join(tmp, "edge.bam")
    write(bam, refs, [rec(0, 50, "end_at_start", M(50)), rec(0, 199, "last_base", M(1)), rec(0, 250, "to_end", M(50)),
                      rec(0, 100, "first_base", M(1))])
    d, _ = depth_a(bam, "chrE:101-200")
    check(d[0] == 1 and d[-1] == 1 and d.sum() == 2 and len(d) == 100, "region [100,200): read ending at 100 excluded, edges included")
    d, _ = depth_a(bam, "chrE:251-300")
    check(len(d) == 50 and set(d) == {1}, "region at the chromosome end")
    p = run("depth", "-i", bam, "-R", "chrE:101-200", "-stdout")
    row = [l for l in p.stdout.splitlines() if not l.startswith("#")][0].split("\t")
    check(row[-1] == "0.02" and row[4] == "100", "mean depth divides by the region length (zero bases included)")
    # ------------------------------------------------------------ 8. non-nested policies that cancel
    refs = [("chrN", 1000)]
    bam = os.path.join(tmp, "nn.bam")
    write(bam, refs, [rec(0, 0, "X", M(100), mapq=10), rec(0, 0, "Y", M(100), mapq=60, flag=0x800)])
    out = os.path.join(tmp, "nn")
    run("compare", "-i", bam, "-R", "chrN:1-100", "-A", "x=3844", "-B", "q=30", "-o", out, "-tracks", "all", "-gz", "no")
    iv = tsv(os.path.join(out, "intervals.tsv"))[0]
    ao = bedgraph(os.path.join(out, "depth_A_only.bedGraph"), "chrN", 0, 100)
    bo = bedgraph(os.path.join(out, "depth_B_only.bedGraph"), "chrN", 0, 100)
    dl = bedgraph(os.path.join(out, "depth_delta.bedGraph"), "chrN", 0, 100)
    rs = {(r["kind"], r["reasons"]): (int(r["records"]), int(r["bases"])) for r in tsv(os.path.join(out, "reasons.tsv"))}
    check(iv["delta_sum"] == "0" and set(dl) == {0} and set(ao) == {1} and set(bo) == {1},
          "net delta 0 while A_only and B_only cancel at every base")
    check(rs.get(("A_only", "mapq")) == (1, 100) and rs.get(("B_only", "supplementary")) == (1, 100),
          "both directions keep their own reasons")
    # ------------------------------------------------------------ 9. NA versus 0
    b1, b2 = os.path.join(tmp, "s1.bam"), os.path.join(tmp, "s2.bam")
    write(b1, [("chrT", 1000), ("chrX", 500)], [rec(0, 0, "a", M(10)), rec(1, 10, "b", M(10))])
    write(b2, [("chrT", 1000)], [rec(0, 0, "c", M(10))])
    figp = os.path.join(tmp, "na.svg")
    p = run("plot", "-i", b1, "-i", b2, "-R", "chrX:1-100", "-w", "50", "-o", figp)
    rows = [l.rstrip("\n").split("\t") for l in open(figp.replace(".svg", ".depth.txt"))][1:]
    check(rows[0][2:] == ["0", "NA"] and rows[10][2:] == ["1", "NA"], "per-base text: 0 inside the reference, NA where a sample lacks it")
    wrows = [l.rstrip("\n").split("\t") for l in open(figp.replace(".svg", ".win.txt"))][1:]
    check(wrows[0][4:8] == ["10", "10", "20.00", "0.20"] and wrows[0][8:] == ["NA", "NA", "NA", "NA"], "window text: NA for the missing sample")
    # ------------------------------------------------------------ 10. the mate overlap moves between mates
    refs = [("chrO", 1000)]
    P1, P2 = 0x1 | 0x2 | 0x40 | 0x20, 0x1 | 0x2 | 0x80 | 0x10
    bam = os.path.join(tmp, "transfer.bam")
    write(bam, refs, [rec(0, 100, "pr", M(100), mapq=20, flag=P1, mate=(0, 100)),   # read 1 first in the file: keeps its bases
                      rec(0, 100, "pr", M(100), mapq=60, flag=P2, mate=(0, 100))])
    one = np.zeros(300, dtype=np.int64)
    one[100:200] = 1
    for extra, exp in ((["-s"], one), (["-s", "-q", "30"], one), ([], 2 * one), (["-q", "30"], one)):
        d, _ = depth_a(bam, "chrO:1-300", *extra)
        check(np.array_equal(d, exp), "fully overlapping pair, depth %s: %s" % (" ".join(extra) or "plain", "1x" if exp.max() == 1 else "2x"))
    out = os.path.join(tmp, "transfer")
    compare(bam, "chrO:1-300", "s", "s,q=30", out)
    rs, iv = reasons4(out), tsv(os.path.join(out, "intervals.tsv"))[0]
    dl = bedgraph(os.path.join(out, "depth_delta.bedGraph"), "chrO", 0, 300)
    cn = bedgraph(os.path.join(out, "depth_counting.bedGraph"), "chrO", 0, 300)
    check(set(dl) == {0} and np.array_equal(cn, -one), "A=s vs B=s,q=30: delta 0 at every base, counting -1 over the pair")
    check(rs.get(("A_only", "mapq")) == (1, 100, 100, 0) and rs.get(("counting", "mate_transfer")) == (1, -100, 0, 100)
          and rs.get(("counting_any", "mate_transfer")) == (1, -100, 0, 100),
          "read 1 is A_only (+100, mapq); read 2 is counting mate_transfer (plus 0, minus 100)")
    check((iv["delta_sum"], iv["A_only_bases"], iv["counting_bases"], iv["counting_transfer_bases"], iv["counting_overlap_bases"])
          == ("0", "100", "-100", "-100", "0"), "intervals: 0 = 100 - 0 + (-100), all of it mate_transfer")
    ev = {r["read_end"]: r for r in tsv(os.path.join(out, "evidence.tsv"))}
    check(ev["1"]["class"] == "A_only" and (ev["1"]["bases_A"], ev["1"]["bases_B"], ev["1"]["plus"], ev["1"]["minus"]) == ("100", "0", "100", "0")
          and ev["1"]["mate_record"] == "-", "evidence read 1: A_only, plus 100")
    check(ev["2"]["class"] == "counting" and ev["2"]["reasons"] == "mate_transfer"
          and (ev["2"]["bases_A"], ev["2"]["bases_B"], ev["2"]["delta"], ev["2"]["plus"], ev["2"]["minus"]) == ("0", "100", "-100", "0", "100")
          and ev["2"]["mate_record"] == ev["1"]["record_id"] and ev["2"]["segments_B"] == "100-200" and ev["2"]["segments_A"] == "-",
          "evidence read 2: counting mate_transfer, minus 100, mate_record = read 1")
    # ------------------------------------------------------------ 11. CIGAR D and the mate overlap together
    refs = [("chrD", 1000)]
    bam = os.path.join(tmp, "delov.bam")
    write(bam, refs, [rec(0, 100, "dp", [(50, "M"), (10, "D"), (50, "M")], flag=P1, mate=(0, 120)),  # [100,150) D[150,160) [160,210)
                      rec(0, 120, "dp", M(100), flag=P2, mate=(0, 100))])                            # [120,220)
    plain = np.zeros(300, dtype=np.int64)
    plain[100:150] += 1
    plain[160:210] += 1
    plain[120:220] += 1
    flat = np.zeros(300, dtype=np.int64)
    flat[100:220] = 1
    for extra, exp in (([], plain), (["-s"], flat), (["-s", "-J"], flat)):
        d, _ = depth_a(bam, "chrD:1-300", *extra)
        check(np.array_equal(d, exp), "D inside a mate overlap, depth %s" % (" ".join(extra) or "plain"))
    out = os.path.join(tmp, "delov1")
    compare(bam, "chrD:1-300", "s,J", "s", out)
    rs, iv = reasons4(out), tsv(os.path.join(out, "intervals.tsv"))[0]
    dl = bedgraph(os.path.join(out, "depth_delta.bedGraph"), "chrD", 0, 300)
    check(set(dl) == {0} and rs.get(("counting", "count_deletions")) == (1, 10, 10, 0)
          and rs.get(("counting", "mate_transfer")) == (1, -10, 0, 10),
          "A=s,J vs B=s: the read with D +10 (count_deletions), its mate -10 (mate_transfer), delta 0")
    check((iv["counting_deletion_bases"], iv["counting_transfer_bases"], iv["delta_sum"]) == ("10", "-10", "0"),
          "intervals: deletion +10, transfer -10")
    out = os.path.join(tmp, "delov2")
    compare(bam, "chrD:1-300", "s,J", "default", out)
    rs, iv = reasons4(out), tsv(os.path.join(out, "intervals.tsv"))[0]
    check(rs.get(("counting", "count_deletions")) == (1, 10, 10, 0) and rs.get(("counting", "mate_overlap")) == (1, -90, 0, 90)
          and iv["delta_sum"] == "-80", "A=s,J vs B=default: +10 count_deletions, -90 mate_overlap, delta -80")
    # ------------------------------------------------------------ 12. base quality
    refs = [("chrQ", 1000)]
    Q10 = bytes([10, 20, 30, 40, 20, 20, 30, 30, 10, 30])
    bam = os.path.join(tmp, "bq.bam")
    write(bam, refs, [rec(0, 0, "q", M(10), qual=Q10),
                      rec(0, 20, "dq", [(3, "M"), (2, "D"), (3, "M")], qual=bytes([5] * 6)),
                      rec(0, 40, "nq", M(10), qual="*"),
                      rec(0, 300, "bm", M(10), flag=P1, mate=(0, 300), qual=bytes([40, 40, 40, 5, 40, 40, 40, 40, 40, 40])),
                      rec(0, 300, "bm", M(10), flag=P2, mate=(0, 300), qual=bytes([40] * 10))])
    for bq, exp in (("20", [0, 1, 1, 1, 1, 1, 1, 1, 0, 1]), ("21", [0, 0, 1, 1, 0, 0, 1, 1, 0, 1]), ("41", [0] * 10)):
        d, _ = depth_a(bam, "chrQ:1-10", "-bq", bq)
        check(d.tolist() == exp, "-bq %s keeps bases with quality >= %s (inclusive): %s" % (bq, bq, exp))
    d, _ = depth_a(bam, "chrQ:21-28", "-bq", "10", "-J")
    check(d.tolist() == [0, 0, 0, 1, 1, 0, 0, 0], "-bq does not apply to CIGAR D (no base): D still counts with -J")
    d, err = depth_a(bam, "chrQ:41-50", "-bq", "20")
    check(set(d) == {1} and "1 条 reads 没有碱基质量" in err and "保留" in err, "QUAL '*' with -bq: kept, every base counted, reported")
    d, err = depth_a(bam, "chrQ:41-50", "-bq", "20", "-noqual", "drop")
    check(set(d) == {0} and "1 条 reads 没有碱基质量" in err and "去除" in err, "-noqual drop removes it, reported")
    d, err = depth_a(bam, "chrQ:41-50", "-bq", "20", "-noqual", "noseq")
    check(set(d) == {1} and "1 条 reads 没有碱基质量" in err, "-noqual noseq keeps it: it has a sequence")
    d, err = depth_a(bam, "chrQ:41-50")
    check(set(d) == {1} and "碱基质量" not in err, "no -bq: missing qualities are not special")
    # SEQ '*' has no qualities either; with it samtools depth -q counts nothing
    ns = rec(0, 0, "ns", M(10), flag=0x100, qual="*")
    ns.lseq = 0
    nos = os.path.join(tmp, "noseq.bam")
    write(nos, refs, [ns, rec(0, 0, "hasseq", M(10), flag=0x100, qual="*")])
    for extra, exp in (((), 2), (("-bq", "20"), 2), (("-bq", "20", "-noqual", "noseq"), 1), (("-bq", "20", "-noqual", "drop"), 0), (("-noqual", "noseq"), 2)):
        d, err = depth_a(nos, "chrQ:1-10", "-x", "0", *extra)
        check(set(d) == {exp} and ("2 条 reads 没有碱基质量" in err) == ("-bq" in extra), "SEQ '*' and QUAL '*', depth %s: %d" % (" ".join(extra) or "(default)", exp))
    out, man = os.path.join(tmp, "noseq"), os.path.join(tmp, "noseq.json")
    compare(nos, "chrQ:1-10", "x=0,bq=20", "x=0,bq=20,noqual=noseq", out)
    rs, m = reasons4(out), json.load(open(os.path.join(out, "manifest.json")))
    check(rs.get(("A_only", "base_quality_unknown")) == (1, 10, 10, 0) and m["policies"]["B"]["base_quality_unknown"] == "noseq"
          and "noseq" in m["definitions"]["missing_quality"], "compare with noqual=noseq: one record, policy and definition in the manifest")
    run("depth", "-i", nos, "-x", "0", "-bq", "20", "-noqual", "noseq", "-o", os.path.join(tmp, "nsd"), "-manifest", man)
    m = json.load(open(man))
    check(m["policies"]["policy"]["base_quality_unknown"] == "noseq" and m["counts"]["base_quality_unknown"] == 2
          and set(m["definitions"]) >= {"missing_sequence", "missing_quality", "mate_overlap_once", "deletions", "supplementary"}, "depth states the same in its manifest")
    out = os.path.join(tmp, "bq1")
    compare(bam, "chrQ:1-10", "bq=20", "default", out)
    rs = reasons4(out)
    check(rs.get(("counting", "base_quality")) == (1, -2, 0, 2), "compare bq=20 vs default: base_quality, minus 2")
    out = os.path.join(tmp, "bq2")
    compare(bam, "chrQ:41-50", "bq=20", "bq=20,noqual=drop", out)
    rs, man = reasons4(out), json.load(open(os.path.join(out, "manifest.json")))
    check(rs.get(("A_only", "base_quality_unknown")) == (1, 10, 10, 0) and man["counts"]["A_base_quality_unknown"] == 1
          and man["counts"]["B_base_quality_unknown"] == 1 and man["policies"]["B"]["base_quality_unknown"] == "drop"
          and man["policies"]["A"]["min_base_quality"] == 20, "compare: base_quality_unknown reason, counts and policy fields")
    # the overlap moves with base quality: read 1's low-quality base passes to read 2
    one = np.zeros(10, dtype=np.int64) + 1
    d, _ = depth_a(bam, "chrQ:301-310", "-s", "-bq", "20")
    check(np.array_equal(d, one), "-s -bq 20: read 2 covers read 1's low-quality base (depth 1 everywhere)")
    out = os.path.join(tmp, "bq3")
    compare(bam, "chrQ:301-310", "s", "s,bq=20", out)
    rs = reasons4(out)
    dl = bedgraph(os.path.join(out, "depth_delta.bedGraph"), "chrQ", 300, 310)
    check(set(dl) == {0} and rs.get(("counting", "base_quality")) == (1, 1, 1, 0) and rs.get(("counting", "mate_transfer")) == (1, -1, 0, 1),
          "A=s vs B=s,bq=20: read 1 +1 base_quality, read 2 -1 mate_transfer, delta 0")
    # several undeterminable attributes on one read: each is counted only when every other condition passes
    bam = os.path.join(tmp, "undet.bam")
    write(bam, [("chrQ", 1000)], [rec(0, 0, "mq255_noqual", M(10), mapq=255, qual="*"), rec(0, 0, "noqual", M(10), qual="*"),
                                   rec(0, 0, "mq255", M(10), mapq=255)])
    d, err = depth_a(bam, "chrQ:1-10", "-q", "10", "-mapq255", "drop", "-bq", "20")
    check(set(d) == {1} and "2 条 reads 的 MAPQ=255" in err and "1 条 reads 没有碱基质量" in err,
          "MAPQ 255 dropped: the read lacking qualities too is not counted as base_quality_unknown (2 MAPQ 255, 1 without qualities)")
    out = os.path.join(tmp, "undet")
    compare(bam, "chrQ:1-10", "q=10,mapq255=drop,bq=20", "default", out)
    man = json.load(open(os.path.join(out, "manifest.json")))
    check(man["counts"]["A_mapq255"] == 2 and man["counts"]["A_base_quality_unknown"] == 1, "compare counts them the same way as depth")
    # ------------------------------------------------------------ 13. inclusive thresholds, de rounding, required flags
    refs = [("chrL", 1000)]
    bam = os.path.join(tmp, "thr.bam")
    write(bam, refs, [rec(0, 0, "mq30", M(10), mapq=30), rec(0, 0, "mq29", M(10), mapq=29),
                      rec(0, 100, "nm1", M(100), tags=[("NM", "C", 1)]), rec(0, 100, "nm2", M(100), tags=[("NM", "C", 2)]),
                      rec(0, 300, "de05", M(100), tags=[("de", "f", 0.05)]), rec(0, 300, "de0501", M(100), tags=[("de", "f", 0.0501)]),
                      rec(0, 500, "f1", M(10), flag=0x1), rec(0, 500, "f3", M(10), flag=0x3), rec(0, 500, "f2", M(10), flag=0x2)])
    d, _ = depth_a(bam, "chrL:1-10", "-q", "30")
    check(set(d) == {1}, "MAPQ threshold is inclusive (30 passes -q 30, 29 does not)")
    for v in ("0.99", "99"):
        d, _ = depth_a(bam, "chrL:101-200", "-minid", v)
        check(set(d) == {1}, "identity threshold inclusive: NM 1 in 100 bases = 0.99 passes -minid %s, NM 2 fails" % v)
    d, _ = depth_a(bam, "chrL:301-400", "-minid", "0.95")
    check(set(d) == {1}, "de 0.05 (stored as 32-bit 0.0500000007) passes -minid 0.95 within 1e-6; de 0.0501 fails")
    d, _ = depth_a(bam, "chrL:301-400", "-minid", "0.9499")
    check(set(d) == {2}, "both de reads pass -minid 0.9499")
    d, _ = depth_a(bam, "chrL:501-510", "-incl", "3")
    check(set(d) == {1}, "required flags need every bit: -incl 3 keeps flag 3, drops flags 1 and 2")
    out = os.path.join(tmp, "thr")
    compare(bam, "chrL:301-400", "minid=0.95", "default", out)
    ev = {r["qname"]: r for r in tsv(os.path.join(out, "evidence.tsv"))}
    check(list(ev) == ["de0501"] and ev["de0501"]["identity"] == "0.9499" and ev["de0501"]["identity_source"] == "de"
          and ev["de0501"]["reasons"] == "identity", "compare evidence: only de 0.0501 fails (identity 0.9499 from de)")
    # ------------------------------------------------------------ 14. mates across task boundaries
    refs = [("chrK", 1_100_000)]
    K = 15
    recs, plain, once = [], np.zeros(1_048_576, dtype=np.int64), np.zeros(1_048_576, dtype=np.int64)
    for k in range(1, K + 1):
        b0 = k * 65_536
        recs += [rec(0, b0 - 50, "k%d" % k, M(100), flag=P1, mate=(0, b0 + 10)),
                 rec(0, b0 + 10, "k%d" % k, M(100), flag=P2, mate=(0, b0 - 50))]
        plain[b0 - 50:b0 + 50] += 1
        plain[b0 + 10:b0 + 110] += 1
        once[b0 - 50:b0 + 110] += 1
    bam = os.path.join(tmp, "tasks.bam")
    write(bam, refs, recs)
    for th in ("1", "4"):
        d, _ = depth_a(bam, "chrK:1-1048576", "-s", "-t", th)
        check(np.array_equal(d, once), "mates on both sides of every 64-kb boundary, depth -s -t %s" % th)
    out = os.path.join(tmp, "tasks")
    compare(bam, "chrK:1-1048576", "s", "default", out, "-t", "4")
    rs, iv = reasons4(out), tsv(os.path.join(out, "intervals.tsv"))[0]
    dl = bedgraph(os.path.join(out, "depth_delta.bedGraph"), "chrK", 0, 1_048_576)
    check(np.array_equal(dl, once - plain) and rs.get(("counting", "mate_overlap")) == (K, -40 * K, 0, 40 * K)
          and iv["counting_overlap_bases"] == str(-40 * K), "compare -t 4: each pair -40 mate_overlap across the boundary")
    # ------------------------------------------------------------ 15. inconsistent mate information: no overlap removal
    refs = [("chrZ", 2000), ("chrY", 2000)]
    recs = [rec(0, 100, "same_end", M(100), flag=P1, mate=(0, 150)), rec(0, 150, "same_end", M(100), flag=P1, mate=(0, 100)),
            rec(0, 300, "mate_unmapped", M(100), flag=P1 | 0x8, mate=(0, 350)), rec(0, 350, "mate_unmapped", M(100), flag=P2, mate=(0, 300)),
            rec(0, 500, "other_chr", M(100), flag=P1, mate=(1, 550)), rec(0, 550, "other_chr", M(100), flag=P2, mate=(0, 500)),
            rec(0, 700, "sec", M(100), flag=P1, mate=(0, 750)), rec(0, 720, "sec", M(100), flag=P1 | 0x100, mate=(0, 750)),
            rec(0, 750, "sec", M(100), flag=P2, mate=(0, 700))]
    bam = os.path.join(tmp, "badmate.bam")
    write(bam, refs, recs)
    plain = np.zeros(1000, dtype=np.int64)
    for r in recs:
        if not r.flag & 0x100:
            plain[r.pos:r.pos + 100] += 1
    exp = plain.copy()
    exp[750:800] -= 1  # only the consistent pair
    d, _ = depth_a(bam, "chrZ:1-1000", "-s")
    check(np.array_equal(d, exp), "-s: same read end, mate unmapped, mate on another reference: no overlap removal")
    sec = exp.copy()
    sec[720:820] += 1
    d, _ = depth_a(bam, "chrZ:1-1000", "-s", "-x", "0")
    check(np.array_equal(d, sec), "-s -x 0: a secondary record counts but takes no part in the pairing")
    # ------------------------------------------------------------ 16. sensitivity to undeterminable reads
    refs = [("chrU", 1000)]
    bam = os.path.join(tmp, "sens.bam")
    write(bam, refs, [rec(0, 100, "u", M(100), mapq=255, flag=P1, mate=(0, 100)), rec(0, 100, "u", M(100), mapq=60, flag=P2, mate=(0, 100)),
                      rec(0, 400, "noid", M(50), tags=[("RG", "Z", "grp1")]), rec(0, 600, "lowq", M(50), qual="*")])
    out = os.path.join(tmp, "sens")
    p = run("compare", "-i", bam, "-R", "chrU:1-1000", "-A", "q=20,s,minid=0.9,bq=10", "-sensitivity", "-o", out, "-tracks", "all", "-gz", "no", "-T", "1")
    rs, iv = reasons4(out), tsv(os.path.join(out, "intervals.tsv"))[0]
    man = json.load(open(os.path.join(out, "manifest.json")))
    dl = bedgraph(os.path.join(out, "depth_delta.bedGraph"), "chrU", 0, 1000)
    check(p.returncode == 0 and man["policies"]["B"]["mapq255"] == "drop" and man["policies"]["B"]["identity_unknown"] == "drop"
          and man["policies"]["B"]["base_quality_unknown"] == "drop" and man["policies"]["A"]["mapq255"] == "keep",
          "-sensitivity: B = A with every undeterminable rule set to drop")
    check(dl.min() == 0 and dl[100:200].sum() == 0 and dl[400:450].sum() == 50 and dl[600:650].sum() == 50 and iv["gained_1"] == "0"
          and iv["B_only_bases"] == "0" and iv["lost_1"] == "100", "sensitivity is monotone (delta >= 0); 100 bases depend on undeterminable reads")
    check(rs.get(("A_only", "mapq255")) == (1, 100, 100, 0) and rs.get(("counting", "mate_transfer")) == (1, -100, 0, 100)
          and rs.get(("A_only", "identity_unknown")) == (1, 50, 50, 0) and rs.get(("A_only", "base_quality_unknown")) == (1, 50, 50, 0),
          "dropping the MAPQ-255 mate moves its bases to the other mate (net 0 there); the other two are A_only")
    check("处处不增" in p.stderr, "sensitivity summary confirms B <= A")
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
