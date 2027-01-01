#!/usr/bin/env python3
"""Validate the GUI's /api/depth results (bins, display buckets, stats) against the oracle."""
import json
import math
import os
import pickle
import random
import re
import subprocess
import sys
import time
import urllib.request

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402
import __main__  # noqa: E402
__main__.Rec = simbam.Rec

BIN, DATA = sys.argv[1], sys.argv[2]
PORT = 8799
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("FAIL:", msg)


def api(token, path, body=None):
    req = urllib.request.Request("http://127.0.0.1:%d%s" % (PORT, path), headers={"X-Token": token, "Content-Type": "application/json"},
                                 data=None if body is None else json.dumps(body).encode())
    with urllib.request.urlopen(req) as r:
        return json.loads(r.read())


def run_job(token, body):
    job = api(token, "/api/depth", body)["job"]
    while True:
        j = api(token, "/api/job?id=%s&wait=2000" % job)
        if j["state"] == "done":
            return j["result"]
        if j["state"] != "running":
            raise RuntimeError(j)


def r2(v):  # Go: math.Round(v*100)/100  (round half away from zero)
    return math.floor(v * 100 + 0.5) / 100 if v >= 0 else -math.floor(-v * 100 + 0.5) / 100


def main():
    refs, recs = pickle.load(open(os.path.join(DATA, "A.pkl"), "rb"))
    orc = simbam.Oracle(refs, recs)
    proc = subprocess.Popen([BIN, "gui", "-p", str(PORT), "-no-browser", "-t", "3", os.path.join(DATA, "A_bai.bam")],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    try:
        token = None
        for _ in range(50):
            line = proc.stdout.readline()
            m = re.search(r"token=([0-9a-f]+)", line)
            if m:
                token = m.group(1)
                break
        time.sleep(0.3)
        info = api(token, "/api/info")
        fid = info["files"][0]["id"]
        rng = random.Random(9)
        cases = [(0, 0, 1_000_000, 1000, 1200), (0, 0, 1_000_000, 1, 600), (0, 599_000, 601_000, 1, 1500), (0, 599_000, 601_000, 7, 100),
                 (0, 123_457, 345_679, 333, 250), (1, 0, 300_000, 10_000_000, 1200), (4, 10, 49_990, 50, 400), (2, 0, 20_000, 100, 800),
                 (0, 0, 1_000_000, 3_000_000, 1000)]
        for _ in range(25):
            tid = rng.choice([0, 0, 1, 4])
            L = refs[tid][1]
            ln = rng.choice([100, 5000, 80000, 400000])
            s = rng.randint(0, max(0, L - ln))
            cases.append((tid, s, min(L, s + ln), rng.choice([1, 2, 10, 100, 1000, 25000]), rng.choice([100, 300, 1200])))
        filters = [(dict(excl=1796), dict()), (dict(excl=1796, mapq=20, noOverlap=True), dict(mapq=20, no_overlap=True)),
                   (dict(excl=0, countDel=True), dict(excl=0, count_del=True)),
                   (dict(excl=1796, unique=True, primary=True, minIdent=0.9, minLen=120),
                    dict(unique=True, primary=True, minid=0.9, minlen=120)),
                   (dict(excl=1796, minIdent=97.5, noOverlap=True), dict(minid=0.975, no_overlap=True)),  # percent
                   (dict(excl=1796, noOverlap=True, overlapFirst=True), dict(no_overlap="first")),
                   (dict(excl=1796, noOverlap=True, overlapFirst=True, minBaseQ=33), dict(no_overlap="first", bq=33))]
        for tid, s, e, B, px in cases:
            for fapi, forc in filters:
                body = {"files": [fid], "mode": "region", "chrom": refs[tid][0], "start": s, "end": e, "bin": B, "px": px,
                        "filter": fapi, "slot": "t"}
                job = api(token, "/api/depth", body)["job"]
                res = None
                while res is None:
                    j = api(token, "/api/job?id=%s&wait=2000" % job)
                    if j["state"] == "done":
                        res = j["result"]
                    elif j["state"] != "running":
                        raise RuntimeError(j)
                seg, tr = res["segs"][0], res["tracks"][0]
                cnt = {}
                d = orc.depth(tid, s, e, counts=cnt, **forc)
                nb = (e - 1) // B - s // B + 1
                maxp = min(max(px, 100) * 2, 20000) if px >= 100 else 2000
                expK = math.ceil(nb / maxp) if nb > maxp and B <= 8 << 20 else 1
                check(seg["k"] == expK, "K %s got %d exp %d" % (body, seg["k"], expK))
                K, U = seg["k"], seg["k"] * B
                u0 = s // U
                n = (e - 1) // U - u0 + 1
                check(seg["n"] == n, "n %s" % body)
                ts = tr["segs"][0]
                bad = 0
                for i in range(n):
                    a, b = max((u0 + i) * U, s), min((u0 + i + 1) * U, e)
                    x = d[a - s:b - s]
                    ok = ts["mean"][i] == r2(x.sum() / len(x)) and ts["minD"][i] == x.min() and ts["maxD"][i] == x.max() and \
                        ts["cov"][i] == math.floor(1000 * np.count_nonzero(x) / len(x) + 0.5) / 10
                    if K > 1:
                        means = []
                        q = a
                        while q < b:
                            qe = min((q // B + 1) * B, b)
                            means.append(np.float32(d[q - s:qe - s].sum() / (qe - q)))
                            q = qe
                        ok = ok and ts["minM"][i] == r2(float(min(means))) and ts["maxM"][i] == r2(float(max(means)))
                    if not ok:
                        bad += 1
                        if bad == 1:
                            print("  unit", i, (a, b), "got", ts["mean"][i], ts["minD"][i], ts["maxD"][i], ts["cov"][i],
                                  "exp", r2(x.sum() / len(x)), x.min(), x.max())
                check(bad == 0, "units %s: %d bad of %d" % (body, bad, n))
                st = tr["stats"]
                L = e - s
                srt = np.sort(d)
                exp = dict(length=L, total=int(d.sum()), covered=int(np.count_nonzero(d)), min=int(d.min()), max=int(d.max()),
                           median=float(srt[max(0, math.ceil(0.5 * L) - 1)]))
                exp.update(reads=cnt["reads"], noIdent=cnt["noident"])
                got = {k: st.get(k, 0) for k in exp}
                check(got == exp, "stats %s\n got %s\n exp %s" % (body, got, exp))
                for th in st["thresholds"]:
                    check(abs(th["pct"] - 100 * np.count_nonzero(d >= th["x"]) / L) < 1e-9, "threshold %s %s" % (body, th))
                check(abs(sum(st["dist"]) - 1) < 1e-3, "dist sums to %s" % sum(st["dist"]))
        # per-base text export (what the GUI saves next to a PNG/SVG)
        import gzip
        import urllib.parse
        fb = api(token, "/api/open", {"path": os.path.join(DATA, "B_csi.bam")})["id"]  # has no chrA
        for files, gz, (tid, s, e), (fapi, forc) in [([fid], False, (0, 100_000, 130_000), filters[0]),
                                                      ([fid], True, (0, 599_000, 601_000), filters[3]),
                                                      ([fid, fb], False, (4, 10, 20_000), filters[1])]:
            q = dict(files=files, mode="region", chrom=refs[tid][0], start=s, end=e, bin=1, filter=fapi, format="siteall",
                     gzip=gz, header=True, name="depth_../x y:%d" % s)
            req = urllib.request.Request("http://127.0.0.1:%d/api/export?q=%s" % (PORT, urllib.parse.quote(json.dumps(q))),
                                         headers={"X-Token": token})
            with urllib.request.urlopen(req) as r:
                disp, raw = r.headers.get("Content-Disposition", ""), r.read()
            want_name = "depth_.._x_y_%d.depth.txt%s" % (s, ".gz" if gz else "")  # / space : -> _
            check(urllib.parse.unquote(disp.split("''")[-1]) == want_name, "export name %s" % disp)
            text = (gzip.decompress(raw) if gz else raw).decode()
            lines = text.splitlines()
            hdr = lines[0].split("\t")
            check(hdr[:2] == ["#Chr", "Pos"] and len(hdr) == 2 + len(files), "export header %s" % hdr)
            d = orc.depth(tid, s, e, **forc)
            exp = ["%s\t%d\t%d%s" % (refs[tid][0], s + i + 1, d[i], "\tNA" * (len(files) - 1)) for i in range(e - s)]
            check(lines[1:] == exp, "per-base export %s:%d-%d (%d lines)" % (refs[tid][0], s, e, len(lines) - 1))
        # window statistics with a step (sliding windows), one and two samples
        def slide_rows(tid, s, e, w, st, d, detail=False):
            rows, k = [], max(0, (s - w) // st)
            while k * st < e:
                a, b = max(k * st, s), min(k * st + w, e)
                if a < b:
                    seg, L = d[a - s:b - s], b - a
                    cov, tot = int(np.count_nonzero(seg)), int(seg.sum())
                    r = "%s\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f" % (refs[tid][0], a + 1, b, L, cov, tot, 100 * cov / L, tot / L)
                    rows.append(r + ("\t%d\t%d" % (seg.min(), seg.max()) if detail else ""))
                k += 1
            return rows

        def export(q):
            req = urllib.request.Request("http://127.0.0.1:%d/api/export?q=%s" % (PORT, urllib.parse.quote(json.dumps(q))),
                                         headers={"X-Token": token})
            try:
                with urllib.request.urlopen(req) as r:
                    return r.status, r.headers.get("Content-Disposition", ""), r.read().decode()
            except urllib.error.HTTPError as ex:
                return ex.code, "", ex.read().decode()

        for fmt_, (tid, s, e), (w, st), (fapi, forc) in [("pandepth", (0, 123_457, 345_679), (10_000, 2_000), filters[0]),
                                                         ("detail", (0, 590_000, 610_000), (1000, 300), filters[3]),
                                                         ("pandepth", (1, 0, 300_000), (500, 1200), filters[1])]:
            q = dict(files=[fid], mode="region", chrom=refs[tid][0], start=s, end=e, bin=w, step=st, filter=fapi, format=fmt_, gzip=False)
            code, disp, text = export(q)
            d = orc.depth(tid, s, e, **forc)
            got = [l for l in text.splitlines() if l and not l.startswith("#")]
            check(code == 200 and "_win%d_step%d" % (w, st) in disp and got == slide_rows(tid, s, e, w, st, d, fmt_ == "detail"),
                  "sliding export %s %s:%d-%d w=%d step=%d (%d lines)" % (fmt_, refs[tid][0], s, e, w, st, len(got)))
        # two samples: matrix of mean depth; B has no chrA: NA (counting contract 2; v1.x wrote 0.00)
        q = dict(files=[fid, fb], mode="region", chrom="chrA", start=200_000, end=260_000, bin=5000, step=2500,
                 filter=filters[0][0], format="pandepth", gzip=False)
        code, disp, text = export(q)
        d = orc.depth(0, 200_000, 260_000)
        exp = []
        for k in range(200_000 // 2500 - 1, 260_000 // 2500):
            a, b = max(k * 2500, 200_000), min(k * 2500 + 5000, 260_000)
            if a < b:
                exp.append("chrA\t%d\t%d\t%.2f\tNA" % (a + 1, b, d[a - 200_000:b - 200_000].sum() / (b - a)))
        got = [l for l in text.splitlines() if l and not l.startswith("#")]
        check(code == 200 and got == exp, "sliding matrix export (%d/%d lines)" % (len(got), len(exp)))
        for bad in (dict(format="bedgraph", bin=1000, step=500), dict(format="pandepth", bin=10_000_000, step=10)):
            q = dict(files=[fid], mode="region", chrom="chrA", start=0, end=100_000, filter=filters[0][0], gzip=False, **bad)
            code, _, text = export(q)
            check(code != 200 and "错误" not in text[:0] and len(text) < 500, "rejected %s -> %d %s" % (bad, code, text[:80]))
        # worker threads can be changed from the page
        info = api(token, "/api/info")
        cpus = info["cpus"]
        check(info["threads"] == min(3, 4 * cpus) and info["threadsFixed"] is True, "started with -t 3: %s" % info)
        for want, exp in ((1, 1), (0, cpus), (10_000, 4 * cpus), (3, min(3, 4 * cpus))):
            r = api(token, "/api/threads", {"threads": want})
            check(r["threads"] == exp and api(token, "/api/info")["threads"] == exp, "threads %d -> %s" % (want, r))
        try:
            api(token, "/api/threads", {"threads": -2})
            check(False, "negative threads accepted")
        except Exception:
            check(True, "")
        api(token, "/api/threads", {"threads": 1})
        body = dict(files=[fid], mode="region", chrom="chrA", start=345_001, end=377_777, bin=97, px=500, filter=dict(excl=1796), slot="t")
        res = run_job(token, body)
        d = orc.depth(0, 345_001, 377_777)
        check(res["tracks"][0]["stats"]["total"] == int(d.sum()), "compute with 1 thread")
        print("TOTAL %d checks, %d failures" % (checks, fails))
    finally:
        proc.terminate()
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
