#!/usr/bin/env python3
"""Regression tests for the v2.2.0 test report ("DepthTrace 问题复现、修改建议与开发路线").

usage: test_report.py BIN SIMDATA_DIR

Every problem of the report is reproduced with its own minimal sample and
checked against its acceptance criteria; the wider cases (random targets,
task boundaries, threads) are checked against counts taken directly from the
simulated records.
"""
import json, os, pickle, random, shutil, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mincase, simbam  # noqa: E402
import __main__  # noqa: E402
__main__.Rec = simbam.Rec

BIN, DATA = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
HERE = os.path.dirname(os.path.abspath(__file__))
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
    if not ok or "-v" in sys.argv:
        print(("ok   " if ok else "FAIL ") + msg, flush=True)


def run(*args, **kw):
    return subprocess.run([BIN] + [str(a) for a in args], capture_output=True, text=True, **kw)


def manifest(d):
    return json.load(open(os.path.join(d, "manifest.json")))


def table(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("# ") and not l.startswith("track")]
    head = [c.lstrip("#") for c in rows[0]]
    return [dict(zip(head, r)) for r in rows[1:] if not r[0].startswith("#")]


# ---------------------------------------------------------------- 1. sensitivity
def sensitivity(tmp):
    os.chdir(tmp)
    for a, o in (("u", "unique"), ("u,bq=20", "implicit"), ("u,q=1,bq=20", "explicit"), ("q=1", "mapq"), ("u,P", "both"), ("u,mapq255=drop", "off")):
        p = run("compare", "-i", "case.bam", "-R", "c:401-500", "-A", a, "-sensitivity", "-o", o)
        check(p.returncode == 0, "-A %s -sensitivity: exit 0" % a)
        if p.returncode:
            continue
        m = manifest(o)
        s = m["summary"]
        want = (0, 0) if o == "off" else (100, 0)
        check((s["A_sum"], s["B_sum"]) == want, "-A %s: A/B sums %s" % (a, (s["A_sum"], s["B_sum"])))
        info = m["params"]["sensitivity"]
        check("mapq255" in info["dropped"] + info.get("already_dropped", []) and info["effective_min_mapq"] == 1 and m["policies"]["B"]["mapq255"] == "drop",
              "-A %s: manifest names the threshold in effect" % a)
        check(s["sensitivity_check"]["positions_B_gt_A"] == 0 and "逐位点检查 100 bp" in p.stderr, "-A %s: B <= A checked at every position" % a)
        p = run("replay", "-manifest", o + "/manifest.json", "-o", o + "_r")
        check(p.returncode == 0 and manifest(o + "_r")["params"]["sensitivity"] == info, "-A %s: sensitivity run replays" % a)
    # known mapping qualities do not change just because the analysis is on
    for mq in (0, 1, 60, 254):
        bam = mincase.write(os.path.join(tmp, "known%d.bam" % mq), [mincase.rec(400, "known", mq)])
        for a in ("u", "u,bq=20", "q=1", "q=1,bq=20"):
            p = run("compare", "-i", bam, "-R", "c:401-500", "-A", a, "-sensitivity", "-o", "k")
            s = manifest("k")["summary"]
            check(p.returncode == 0 and s["A_sum"] == s["B_sum"] == (0 if mq == 0 else 100), "MAPQ %d, -A %s: unchanged (%d/%d)" % (mq, a, s["A_sum"], s["B_sum"]))
    p = run("compare", "-i", "case.bam", "-R", "c:401-500", "-A", "P,s", "-sensitivity", "-o", "none")
    check(p.returncode == 2 and "没有会产生不可判断" in p.stderr, "a rule without quality thresholds is refused")
    # a rule file (JSON) goes through the same function
    run("policy", "-u", "-bq", "20", "-o", "u.json")
    p = run("compare", "-i", "case.bam", "-R", "c:401-500", "-A", "u.json", "-sensitivity", "-o", "file")
    check(manifest("file")["policies"]["B"] == manifest("implicit")["policies"]["B"], "rule file and inline rule give the same rule B")
    # reads without identity or base qualities
    recs = [mincase.rec(100, "noid", 60), mincase.rec(300, "noqual", 60, q="*"), mincase.rec(500, "good", 60)]
    recs[1].tags = recs[2].tags = [("NM", "C", 0)]
    bam = mincase.write(os.path.join(tmp, "undet.bam"), recs)
    for a, want in (("minid=0.9", (300, 200)), ("bq=20", (300, 200)), ("minid=0.9,bq=20", (300, 100)), ("u,minid=0.9,bq=20", (300, 100))):
        run("compare", "-i", bam, "-R", "c", "-A", a, "-sensitivity", "-o", "ud")
        s = manifest("ud")["summary"]
        check((s["A_sum"], s["B_sum"]) == want, "-A %s: %s" % (a, (s["A_sum"], s["B_sum"])))
    # old manifests of the affected runs replay as recorded, with a warning
    m = manifest("implicit")
    m["format"], m["tool"]["name"], m["tool"]["version"] = "deptrace-manifest/2", "deptrace", "2.2.0"
    m["policies"]["B"]["mapq255"] = "keep"
    m["params"]["sensitivity"] = "B = A 但不可判断的 reads 全部去除"
    m["outputs"] = []
    m["summary"] = {"delta_sum": 0}
    json.dump(m, open("old.json", "w"))
    p = run("replay", "-manifest", "old.json", "-o", "old_r")
    check(p.returncode == 3 and "漏掉 MAPQ=255" in p.stderr, "replay warns about a sensitivity manifest made with the defect")


# ---------------------------------------------------------------- 2. replay of BED names
def bed_names(tmp):
    os.chdir(tmp)
    beds = {"three": "c\t0\t1000\n", "four": "c\t0\t1000\tsegment\n", "dot": "c\t0\t1000\t.\n", "dash": "c\t0\t1000\t-\n",
            "custom": "c\t0\t300\tgene A;exon 1\nc\t300\t600\t第一外显子\nc\t600\t1000\ta_b\n",
            "mixed": "c\t0\t300\nc\t300\t600\tnamed\nc\t600\t1000\t.\n", "spaces": "c 0 300 x\nc 300 1000\n",
            "empty": "c\t0\t300\t\t0\t+\nc\t300\t1000\tb\t0\t-\n", "repeat": "c\t0\t300\nc\t0\t300\nc\t100\t400\tz\n"}
    for name, text in beds.items():
        open(name + "_.bed", "w").write(text)
        p = run("compare", "-i", "case.bam", "-b", name + "_.bed", "-A", "default", "-B", "q=30", "-o", "n_" + name, "-evidence")
        q = run("replay", "-manifest", "n_%s/manifest.json" % name, "-o", "n_%s_r" % name)
        same = open("n_%s/intervals.tsv" % name).read() == open("n_%s_r/intervals.tsv" % name).read()
        check(p.returncode == 0 and q.returncode == 0 and same, "BED with %s names replays, exit %d, interval table %s" % (name, q.returncode, "equal" if same else "differs"))
        r1, r2 = manifest("n_" + name)["regions"], manifest("n_%s_r" % name)["regions"]
        check(r1 == r2, "%s: regions and names carried over unchanged" % name)
    names = [r["name"] for r in table("n_custom/intervals.tsv")]
    check(names == ["gene A;exon 1", "第一外显子", "a_b"], "names keep spaces and other characters: %s" % names)
    check([r["name"] for r in table("n_empty/intervals.tsv")] == ["-", "b"], "an empty name column is no name")
    check([r["name"] for r in table("n_three/intervals.tsv")] == ["-"] and "name" not in manifest("n_three")["regions"][0], "three columns: no name in table or manifest")
    # a real change of name is still found
    m = manifest("n_four")
    m["regions"][0]["name"] = "renamed"
    json.dump(m, open("renamed.json", "w"))
    q = run("replay", "-manifest", "renamed.json", "-o", "renamed_r")
    check(q.returncode == 1 and "不同  intervals.tsv" in q.stderr, "a changed name still fails the replay")
    # manifests of earlier releases: three- and four-column BED, records digest
    for f in sorted(os.listdir(os.path.join(HERE, "legacy"))):
        if not f.endswith(".json") or not f.startswith("deptrace"):
            continue
        q = run("replay", "-manifest", os.path.join(HERE, "legacy", f), "-i", "case.bam", "-o", "legacy_r")
        rep = json.load(open("legacy_r/replay_report.json"))
        check(q.returncode == 0 and rep["record_content"] == "same" and rep["outputs"] == "same", "%s (made by %s) replays with equal results" % (f, rep["made_by"]))


# ---------------------------------------------------------------- 3. reads between the targets
def undet(d):
    m = manifest(d)
    c = m["counts"]
    return c["A_mapq255"], c["B_mapq255"], m["inputs"][0].get("records", {}).get("count")


def gaps(tmp):
    os.chdir(tmp)
    A, B = "q=20", "q=20,mapq255=drop"

    def go(bam, bed, *extra):
        p = run("compare", "-i", bam, "-b", bed, "-A", A, "-B", B, "-identity", "records", "-o", "g", *extra)
        assert p.returncode == 0, p.stderr
        return undet("g")
    check(go("case.bam", "gap.bed") == (0, 0, 2), "MAPQ 255 read in the gap: not counted")
    mincase.write("in.bam", mincase.records(700))
    check(go("in.bam", "gap.bed") == (1, 1, 3), "the read moved into a target: counted once under each rule")
    cases = {600: (0, 0, 2), 601: (1, 1, 3), 799: (1, 1, 3), 800: (0, 0, 2), 0: (0, 0, 2), 1: (1, 1, 3), 199: (1, 1, 3), 200: (0, 0, 2)}
    for at, want in cases.items():  # touching a target at either side, or overlapping it by 1 bp
        mincase.write("at.bam", mincase.records(at))
        got = go("at.bam", "gap.bed")
        check(got == want, "MAPQ 255 read at %d-%d: %s" % (at, at + 100, got))
    open("two.bed", "w").write("c\t420\t430\ta\nc\t460\t470\tb\n")
    open("dup.bed", "w").write("c\t100\t200\tone\nc\t400\t500\tx\nc\t400\t500\tx\nc\t450\t460\ty\n")
    for th in (1, 2, 4):
        for ev in ((), ("-evidence",)):
            check(go("case.bam", "two.bed", "-t", th, *ev) == (1, 1, 1), "one read across two targets counts once (%d threads%s)" % (th, " evidence" if ev else ""))
            check(go("case.bam", "dup.bed", "-t", th, *ev) == (1, 1, 3), "repeated and nested BED rows: counted once (%d threads%s)" % (th, " evidence" if ev else ""))
    for bed, want in (("gap.bed", 0), ("two.bed", 1), ("dup.bed", 1)):
        run("depth", "-i", "case.bam", "-b", bed, "-q", 20, "-o", "dp", "-manifest", "dp.json")
        check(json.load(open("dp.json"))["counts"]["mapq255"] == want, "depth -b %s: same count (%d)" % (bed, want))
    run("depth", "-i", "case.bam", "-R", "c:401-450", "-R", "c:420-500", "-q", 20, "-o", "dp", "-manifest", "dp.json")
    check(json.load(open("dp.json"))["counts"]["mapq255"] == 1, "depth with overlapping -R: the read counts once")
    # random targets on a large simulation: many tasks, gaps, long and spliced reads
    refs, recs = pickle.load(open(os.path.join(DATA, "A.pkl"), "rb"))
    bam = os.path.join(DATA, "A_bai.bam")
    rng = random.Random(11)
    for k in range(6):
        bed = []
        for _ in range(rng.choice((5, 60, 400))):
            t = rng.randrange(len(refs))
            L = refs[t][1]
            s = rng.randrange(L)
            bed.append((t, s, min(L, s + rng.choice((1, 20, 300, 5000, 90000)))))
        open("rnd.bed", "w").write("".join("%s\t%d\t%d\n" % (refs[t][0], s, e) for t, s, e in bed))
        uni = {}
        for t, s, e in sorted(bed):
            u = uni.setdefault(t, [])
            if u and s <= u[-1][1]:
                u[-1][1] = max(u[-1][1], e)
            else:
                u.append([s, e])

        def meets(r, end):
            return any(s < end and e > r.pos for s, e in uni.get(r.ref, []))
        a255 = nrec = reads = 0
        for r in recs:
            if r.ref < 0:
                continue
            if meets(r, max(r.rend, r.pos + 1)):
                nrec += 1
            if not r.blocks or r.flag & 1796 or r.mapq < 20 or not meets(r, r.blocks[-1][1]):
                continue
            reads += 1
            a255 += r.mapq == 255
        got = [go(bam, "rnd.bed", "-t", th, "-tracks", "none", *ev) for th, ev in ((1, ()), (3, ("-evidence",)))]
        c = manifest("g")["counts"]
        check(got[0] == got[1] == (a255, a255, nrec), "random targets %d (%d rows): MAPQ 255 %s, records and threads agree with the simulation (%s)" % (k, len(bed), got, (a255, a255, nrec)))
        check(c["A_reads"] == reads and c["B_reads"] == reads - a255, "random targets %d: %d reads under A" % (k, reads))
        run("depth", "-i", bam, "-b", "rnd.bed", "-q", 20, "-o", "dp", "-manifest", "dp.json", "-t", 3)
        check(json.load(open("dp.json"))["counts"]["mapq255"] == a255, "random targets %d: depth -b counts the same reads" % k)


def main():
    tmp = tempfile.mkdtemp(prefix="report_")
    mincase.make(tmp)
    try:
        sensitivity(tmp)
        bed_names(tmp)
        gaps(tmp)
        for f in EXTRA:
            f(tmp)
    finally:
        os.chdir("/")
        shutil.rmtree(tmp)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


EXTRA = []

if __name__ == "__main__":
    main()
