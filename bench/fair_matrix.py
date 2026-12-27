#!/usr/bin/env python3
"""Fair performance matrix (review section 6).

usage: fair_matrix.py --bin depthtrace --short SR.bam --long LR.bam --out DIR
                      [--old NAME=BIN ...] [--bam NAME=BAM ...] [--threads 1,2] [--reps 3] [--json r.json] [--md r.md]
                      [--only w1,w2,...]

Workloads, each with fixed outputs and an equality check of the results:
  w1  two policies: the same engine run twice (depth A, depth B) against one
      compare run; window statistics only; per-window sums must agree
  w2  first and repeated queries: cold page cache (posix_fadvise DONTNEED on
      the BAM and its index), warm page cache; absolute times, mean and SD
  w3  viewer: a fixed sequence of 12 shifted 500-kb views, the same views
      with a new filter, then the first views again; p50/p95 per phase,
      block-cache hit rate, memory after a cancelled whole-chromosome job
  w4  batch figures: block cache off, default and 4x; time, peak RSS,
      bytes written; figure data identical across settings
  w5  per-base output at the same compression level for every build
      (zlevel 1 and 5) plus each build's default; time, CPU, RSS, size,
      digest of the uncompressed text
  w6  threads (--threads) on short and long reads and dispersed / overlapping
      BED: speedup, total vs unique decompressed blocks (decode once)
  w7  this build against each --old build: windows, per-base output (zlevel
      1), index, compare, figures and viewer requests on --short, --long and
      every --bam; the builds take turns in every repetition, outputs must
      agree
Every timing is the median of --reps runs unless stated; CPU = user+sys of
the process; RSS = peak resident set of the process (VmHWM, polled every 10 ms).
"""
import argparse, glob, gzip, hashlib, json, os, random, re, shutil, statistics, subprocess, sys, tempfile, time, urllib.request

PROF = re.compile(r"解压 (\d+) 个，唯一 (\d+) 个")
DISK = re.compile(r"磁盘读取 ([\d.]+) MB")


def hwm(pid):
    try:
        with open("/proc/%d/status" % pid) as f:
            for l in f:
                if l.startswith("VmHWM:"):
                    return int(l.split()[1]) / 1024
    except OSError:
        pass
    return None


def run(cmd, env=None):
    """Wall, CPU (user+sys) and peak RSS of one run. Peak RSS is the
    process's own high-water mark (VmHWM, polled), not ru_maxrss: on Linux
    ru_maxrss also keeps the RSS of the forking parent (this Python) from
    before exec, which would hide anything smaller."""
    t0 = time.perf_counter()
    errf = tempfile.TemporaryFile()
    p = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=errf, env=env)
    peak = 0.0
    while True:
        pid, st, ru = os.wait4(p.pid, os.WNOHANG)
        if pid:
            break
        v = hwm(p.pid)
        if v:
            peak = max(peak, v)
        time.sleep(0.01)
    dt = time.perf_counter() - t0
    errf.seek(0)
    err = errf.read().decode(errors="replace")
    errf.close()
    if st != 0:
        raise SystemExit("failed: %s\n%s" % (" ".join(cmd), err[-2000:]))
    r = dict(wall=dt, cpu=ru.ru_utime + ru.ru_stime, rss=peak)
    m = PROF.search(err)
    if m:
        r["blocks"], r["unique"] = int(m.group(1)), int(m.group(2))
    m = DISK.search(err)
    if m:
        r["disk_mb"] = float(m.group(1))
    return r


def drop_cache(*paths):
    for p in paths:
        if os.path.exists(p):
            fd = os.open(p, os.O_RDONLY)
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
            os.close(fd)


def warm(*paths):
    for p in paths:
        with open(p, "rb") as f:
            while f.read(1 << 24):
                pass


def med(rs, k):
    v = [r[k] for r in rs if k in r]
    return statistics.median(v) if v else None


def summary(rs):
    out = {k: med(rs, k) for k in ("wall", "cpu", "rss", "blocks", "unique", "disk_mb")}
    out["walls"] = [round(r["wall"], 3) for r in rs]
    return out


def dirbytes(*paths):
    n = 0
    for p in paths:
        if os.path.isdir(p):
            for root, _, files in os.walk(p):
                n += sum(os.path.getsize(os.path.join(root, f)) for f in files)
        elif os.path.exists(p):
            n += os.path.getsize(p)
    return n


def textdigest(path):
    h = hashlib.sha256()
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as f:
        while True:
            b = f.read(1 << 22)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def win_sums(prefix):
    out = []
    with gzip.open(prefix + ".win.stat.gz", "rt") as f:
        for l in f:
            if l.startswith("#"):
                continue
            x = l.split("\t")
            out.append((x[0], int(x[1]), int(x[5])))  # Chr Start(1-based) TotalDepth
    return out


class Gui:
    def __init__(self, binary, files, port, threads, cache=None):
        args = [binary, "gui", "-no-browser", "-p", str(port), "-t", str(threads)]
        if cache is not None:
            args += ["-cache", str(cache)]
        self.port = port
        self.p = subprocess.Popen(args + files, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        self.token = None
        for _ in range(100):
            m = re.search(r"token=([0-9a-f]+)", self.p.stdout.readline())
            if m:
                self.token = m.group(1)
                break
        if not self.token:
            raise SystemExit("viewer did not start")
        time.sleep(0.3)
        self.ids = [f["id"] for f in self.api("/api/info")["files"]]

    def api(self, path, body=None):
        req = urllib.request.Request("http://127.0.0.1:%d%s" % (self.port, path),
                                     headers={"X-Token": self.token, "Content-Type": "application/json"},
                                     data=None if body is None else json.dumps(body).encode())
        with urllib.request.urlopen(req) as r:
            return json.loads(r.read())

    def submit(self, chrom, s, e, flt=None, px=1200, slot="bench"):
        body = {"files": self.ids, "mode": "region", "chrom": chrom, "start": s, "end": e, "bin": 1, "px": px,
                "filter": flt or {"excl": 1796}, "slot": slot}
        return self.api("/api/depth", body)["job"]

    def wait(self, job):
        while True:
            j = self.api("/api/job?id=%s&wait=5000" % job)
            if j["state"] in ("done", "error", "cancelled"):
                return j

    def view(self, chrom, s, e, flt=None):
        t0 = time.perf_counter()
        self.wait(self.submit(chrom, s, e, flt))
        return time.perf_counter() - t0

    def caches(self):
        """Hits, misses, bytes and budget of the block cache and the summary tiles together."""
        st = self.api("/api/stats")
        return {k: sum(st.get(c, {}).get(k, 0) for c in ("cache", "tiles")) for k in ("hits", "misses", "bytes", "budget")}

    def close(self):
        self.p.terminate()
        self.p.wait()


def refnames(bam):
    """Names and lengths of the references of a BAM."""
    import struct
    with gzip.open(bam, "rb") as f:
        f.read(4)
        f.read(struct.unpack("<i", f.read(4))[0])
        out = []
        for _ in range(struct.unpack("<i", f.read(4))[0]):
            n = f.read(struct.unpack("<i", f.read(4))[0])[:-1].decode()
            out.append((n, struct.unpack("<i", f.read(4))[0]))
    return out


def pct(v, p):
    v = sorted(v)
    return v[max(0, min(len(v) - 1, int(round(p * (len(v) - 1)))))]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bin", required=True)
    ap.add_argument("--short", required=True)
    ap.add_argument("--long", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--old", action="append", default=[], help="NAME=BIN of an earlier build for w5 and w7")
    ap.add_argument("--bam", action="append", default=[], help="NAME=BAM, one more file for w7")
    ap.add_argument("--threads", default="1,2")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--only", default="")
    ap.add_argument("--json", default="")
    ap.add_argument("--md", default="")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    B, S, L, O = a.bin, a.short, a.long, a.out
    T = str(min(max(int(x) for x in a.threads.split(",")), os.cpu_count() or 1))
    only = set(x for x in a.only.split(",") if x)
    res = {"machine": dict(cpus=os.cpu_count(), platform=sys.platform), "bin": B,
           "version": subprocess.run([B, "version"], capture_output=True, text=True).stdout.strip(), "threads": T}
    md = ["# DepthTrace fair performance matrix", "", "%s, %d CPU cores, %d repetitions (median), threads %s" % (
        res["version"], os.cpu_count(), a.reps, T), ""]
    sref = subprocess.run(["python3", "-c", "import gzip,struct;f=gzip.open('%s','rb');f.read(4);f.read(struct.unpack('<i',f.read(4))[0]);"
                           "n=struct.unpack('<i',f.read(4))[0];l=struct.unpack('<i',f.read(4))[0];print(f.read(l)[:-1].decode())" % S],
                          capture_output=True, text=True).stdout.strip()

    # ---------------------------------------------------------------- w1
    if not only or "w1" in only:
        warm(S)
        two, one = [], []
        for _ in range(a.reps):
            ra = run([B, "depth", "-i", S, "-o", O + "/w1a", "-w", "1000", "-t", T, "-profile"])
            rb = run([B, "depth", "-i", S, "-o", O + "/w1b", "-w", "1000", "-q", "30", "-P", "-t", T, "-profile"])
            two.append(dict(wall=ra["wall"] + rb["wall"], cpu=ra["cpu"] + rb["cpu"], rss=max(ra["rss"], rb["rss"]),
                            blocks=ra["blocks"] + rb["blocks"], unique=ra["unique"] + rb["unique"], disk_mb=ra["disk_mb"] + rb["disk_mb"]))
            shutil.rmtree(O + "/w1c", ignore_errors=True)
            one.append(run([B, "compare", "-i", S, "-R", sref, "-A", "default", "-B", "q=30,P", "-w", "1000", "-tracks", "none",
                            "-o", O + "/w1c", "-t", T, "-profile"]))
        # equality: every window sum of the two depth runs equals A_sum / B_sum of compare
        wa, wb = win_sums(O + "/w1a"), win_sums(O + "/w1b")
        rows = [l.rstrip("\n").split("\t") for l in open(O + "/w1c/intervals.tsv") if not l.startswith("#")]
        hdr = open(O + "/w1c/intervals.tsv").readline().lstrip("#").rstrip("\n").split("\t")
        iv = [dict(zip(hdr, r)) for r in rows]
        same = len(iv) == len(wa) == len(wb) and all(int(r["A_sum"]) == x[2] and int(r["B_sum"]) == y[2] for r, x, y in zip(iv, wa, wb))
        out_two = dirbytes(O + "/w1a.win.stat.gz", O + "/w1a.chr.stat.gz", O + "/w1b.win.stat.gz", O + "/w1b.chr.stat.gz")
        out_one = dirbytes(O + "/w1c/intervals.tsv", O + "/w1c/reasons.tsv")
        res["w1"] = dict(two_runs=summary(two), compare=summary(one), equal_windows=same, windows=len(iv), out_two=out_two, out_one=out_one)
        s2, s1 = res["w1"]["two_runs"], res["w1"]["compare"]
        md += ["## w1 two policies (window statistics, 1 kb, short reads)", "",
               "| run | wall s | CPU s | peak RSS MB | blocks (unique) | disk read MB | output bytes |", "|---|---|---|---|---|---|---|",
               "| depth A + depth B | %.2f | %.2f | %.0f | %d (%d) | %.0f | %d |" % (s2["wall"], s2["cpu"], s2["rss"], s2["blocks"], s2["unique"], s2["disk_mb"], out_two),
               "| compare A vs B | %.2f | %.2f | %.0f | %d (%d) | %.0f | %d |" % (s1["wall"], s1["cpu"], s1["rss"], s1["blocks"], s1["unique"], s1["disk_mb"], out_one),
               "", "%d windows; window sums of A and B identical in both: %s." % (len(iv), same), ""]
        print("w1", json.dumps(res["w1"]), flush=True)

    # ---------------------------------------------------------------- w2
    if not only or "w2" in only:
        res["w2"] = {}
        md += ["## w2 first and repeated queries", "", "| workload | page cache | walls s | mean ± SD s |", "|---|---|---|---|"]
        for name, cmd, files in (("depth_w1k", [B, "depth", "-i", S, "-o", O + "/w2", "-w", "1000", "-t", T], [S, S + ".bai"]),
                                 ("compare", [B, "compare", "-i", S, "-R", sref, "-A", "default", "-B", "q=30,P", "-w", "1000", "-tracks", "none",
                                              "-o", O + "/w2c", "-t", T], [S, S + ".bai"])):
            for state in ("cold", "warm"):
                rs = []
                if state == "warm":
                    warm(*files)
                for _ in range(a.reps):
                    if state == "cold":
                        drop_cache(*files)
                    rs.append(run(cmd))
                w = [r["wall"] for r in rs]
                res["w2"]["%s_%s" % (name, state)] = summary(rs)
                md.append("| %s | %s | %s | %.2f ± %.2f |" % (name, state, ", ".join("%.2f" % x for x in w), statistics.mean(w),
                                                             statistics.stdev(w) if len(w) > 1 else 0))
        md += ["", "Cold: the BAM and its index dropped from the page cache (posix_fadvise DONTNEED) before every run.", ""]
        print("w2", json.dumps(res["w2"]), flush=True)

    # ---------------------------------------------------------------- w3
    if not only or "w3" in only:
        res["w3"] = {}
        md += ["## w3 viewer: fixed query sequence (12 shifted 500-kb views)", "",
               "| memory (-cache) | phase | p50 ms | p95 ms | total s | hit rate |", "|---|---|---|---|---|---|"]
        warm(S)
        views = [(3_000_000 + i * 125_000, 3_500_000 + i * 125_000) for i in range(12)]
        for cache in (0, 512):
            ph = {"first": [], "new_filter": [], "again": []}
            hits = {}
            for rep in range(a.reps):
                g = Gui(B, [S], 8895, int(T), cache=cache)
                try:
                    for name, flt in (("first", None), ("new_filter", {"excl": 1796, "mapq": 1}), ("again", None)):
                        st0 = g.caches()
                        ph[name] += [g.view(sref, s, e, flt) for s, e in views]
                        st1 = g.caches()
                        h, m = st1.get("hits", 0) - st0.get("hits", 0), st1.get("misses", 0) - st0.get("misses", 0)
                        hits.setdefault(name, []).append(h / (h + m) if h + m else 0.0)
                    if rep == 0:  # resources after a cancelled whole-chromosome job
                        base = g.api("/api/stats?gc=1")
                        job = g.submit(sref, 0, 20_000_000, slot="big")
                        time.sleep(0.5)
                        mid = g.api("/api/stats")
                        g.submit(sref, 3_000_000, 3_100_000, slot="big")  # same slot: cancels the big job
                        g.wait(job)
                        time.sleep(1)
                        after = g.api("/api/stats?gc=1")
                        held = g.caches()
                        res["w3"]["cancel_%d" % cache] = dict(rss_before=base["rss"], rss_during=mid["rss"], rss_after_gc=after["rss"],
                                                              running_after=after["running"], goroutines_before=base["goroutines"],
                                                              goroutines_after=after["goroutines"],
                                                              cache_bytes_after=held["bytes"],
                                                              cache_budget=held["budget"])
                finally:
                    g.close()
            for name, v in ph.items():
                res["w3"]["%s_cache%d" % (name, cache)] = dict(p50=pct(v, .5), p95=pct(v, .95), total=sum(v) / a.reps,
                                                               hit_rate=statistics.mean(hits[name]))
                md.append("| %s | %s | %.0f | %.0f | %.2f | %.0f%% |" % ("%d MB" % cache if cache else "off", name, 1000 * pct(v, .5),
                                                                       1000 * pct(v, .95), sum(v) / a.reps, 100 * statistics.mean(hits[name])))
        md += ["", "Phases: first = 12 views stepping 125 kb (each overlaps the previous by 375 kb); new_filter = the same views "
               "with MAPQ ≥ 1 (results recomputed from what is in memory); again = the first views once more (served by the result cache)."]
        for cache in (0, 512):
            c = res["w3"].get("cancel_%d" % cache, {})
            md.append("Cancelled whole-chromosome job, -cache %s: RSS %.0f → %.0f MB while running → %.0f MB after cancel and GC "
                      "(caches holding %.0f of %.0f MB); running jobs after cancel %s; goroutines %s → %s." % (
                          "%d MB" % cache if cache else "off", c.get("rss_before", 0) / 2**20, c.get("rss_during", 0) / 2**20,
                          c.get("rss_after_gc", 0) / 2**20, c.get("cache_bytes_after", 0) / 2**20, c.get("cache_budget", 0) / 2**20,
                          c.get("running_after"), c.get("goroutines_before"), c.get("goroutines_after")))
        md.append("")
        print("w3", json.dumps(res["w3"]), flush=True)

    # ---------------------------------------------------------------- w4
    if not only or "w4" in only:
        rnd = random.Random(5)
        bed = O + "/w4.bed"
        with open(bed, "w") as f:
            for i, s in enumerate(sorted(rnd.randrange(0, 19_900_000) for _ in range(100))):
                f.write("%s\t%d\t%d\tg%03d\n" % (sref, s, s + 20000 + (i % 7) * 5000, i))
        res["w4"] = {}
        md += ["## w4 batch figures (100 regions, SVG + per-base text)", "", "| block cache | wall s | CPU s | peak RSS MB | bytes written | data digest |",
               "|---|---|---|---|---|---|"]
        digests = {}
        warm(S)
        for cache in (0, 64, 256):
            rs = []
            for _ in range(a.reps):
                shutil.rmtree(O + "/w4", ignore_errors=True)
                rs.append(run([B, "plot", "-i", S, "-b", bed, "-w", "1000", "-o", O + "/w4", "-t", T, "-cache", str(cache)]))
            h = hashlib.sha256()
            for fn in sorted(os.listdir(O + "/w4")):
                if fn.endswith((".txt", ".gz")):
                    h.update(textdigest(os.path.join(O + "/w4", fn)).encode())
            digests[cache] = h.hexdigest()[:16]
            res["w4"]["cache%d" % cache] = dict(summary(rs), bytes=dirbytes(O + "/w4"), data_digest=digests[cache])
            r = res["w4"]["cache%d" % cache]
            md.append("| %s | %.2f | %.2f | %.0f | %d | %s |" % ("%d MB" % cache if cache else "off", r["wall"], r["cpu"], r["rss"], r["bytes"], digests[cache]))
        md += ["", "Figure data identical across cache settings: %s." % (len(set(digests.values())) == 1), ""]
        print("w4", json.dumps(res["w4"]), flush=True)

    # ---------------------------------------------------------------- w5
    if not only or "w5" in only:
        builds = [("this", B)] + [tuple(x.split("=", 1)) for x in a.old]
        res["w5"] = {}
        md += ["## w5 per-base output (every position of %s, BGZF)" % sref, "",
               "| build | zlevel | wall s | CPU s | peak RSS MB | bytes | text digest |", "|---|---|---|---|---|---|---|"]
        warm(S)
        for name, bp in builds:
            hz = "-zlevel" in subprocess.run([bp, "depth", "-h"], capture_output=True, text=True).stderr
            for lev in ((None, "1", "5") if hz else (None,)):
                rs = []
                for _ in range(a.reps):
                    cmd = [bp, "depth", "-i", S, "-o", O + "/w5", "-a", "-t", T]
                    if lev:
                        cmd += ["-zlevel", lev]
                    rs.append(run(cmd))
                site = O + "/w5.site.gz"
                dg = textdigest(site)[:16]
                key = "%s_%s" % (name, lev or "default")
                res["w5"][key] = dict(summary(rs), bytes=os.path.getsize(site), digest=dg)
                r = res["w5"][key]
                md.append("| %s | %s | %.2f | %.2f | %.0f | %d | %s |" % (name, lev or "default", r["wall"], r["cpu"], r["rss"], r["bytes"], dg))
        md += [""]
        print("w5", json.dumps(res["w5"]), flush=True)

    # ---------------------------------------------------------------- w6
    if not only or "w6" in only:
        rnd = random.Random(5)
        disp, ovl = O + "/w6_dispersed.bed", O + "/w6_overlap.bed"
        with open(disp, "w") as f:
            for s in sorted(rnd.randrange(0, 19_999_000) for _ in range(20000)):
                f.write("%s\t%d\t%d\n" % (sref, s, s + 150))
        with open(ovl, "w") as f:
            for i in range(5000):
                s = 5_000_000 + i * 400
                f.write("%s\t%d\t%d\tt%d\n" % (sref, s, s + 2000, i))
        lref = "chrL"
        res["w6"] = {}
        md += ["## w6 threads and decode-once", "", "| workload | threads | wall s | speedup | CPU s | peak RSS MB | blocks | unique | repeated |",
               "|---|---|---|---|---|---|---|---|---|"]
        warm(S, L)
        for name, cmd in (("short_w1k", [B, "depth", "-i", S, "-o", O + "/w6", "-w", "1000"]),
                          ("long_w1k", [B, "depth", "-i", L, "-o", O + "/w6l", "-w", "1000"]),
                          ("bed_dispersed", [B, "depth", "-i", S, "-o", O + "/w6d", "-b", disp]),
                          ("bed_overlapping", [B, "depth", "-i", S, "-o", O + "/w6o", "-b", ovl]),
                          ("long_compare", [B, "compare", "-i", L, "-R", lref, "-A", "default", "-B", "P,minid=0.9", "-w", "1000",
                                            "-tracks", "none", "-o", O + "/w6c"])):
            t1 = None
            for th in a.threads.split(","):
                rs = []
                for _ in range(a.reps):
                    shutil.rmtree(O + "/w6c", ignore_errors=True)
                    rs.append(run(cmd + ["-t", th, "-profile"]))
                r = summary(rs)
                t1 = t1 or r["wall"]
                res["w6"]["%s_t%s" % (name, th)] = r
                md.append("| %s | %s | %.2f | %.2f | %.2f | %.0f | %s | %s | %s |" % (name, th, r["wall"], t1 / r["wall"], r["cpu"], r["rss"],
                                                                                   r.get("blocks"), r.get("unique"),
                                                                                   (r["blocks"] - r["unique"]) if r.get("blocks") else "—"))
        md += ["", "blocks = BGZF blocks decompressed (repeats included); unique = distinct blocks; repeated = decompressed again "
               "(task boundaries, overlapping regions not served by the cache).", ""]
        print("w6", json.dumps(res["w6"]), flush=True)

    # ---------------------------------------------------------------- w7
    if (not only or "w7" in only) and a.old:
        builds = [("this", B)] + [tuple(x.split("=", 1)) for x in a.old]
        res["w7"] = {}
        md += ["## w7 this build against earlier ones", "",
               "| data | work | threads | " + " | ".join("%s: wall s (CPU s, RSS MB)" % n for n, _ in builds) + " | speedup | same output |",
               "|---|---|---|" + "---|" * len(builds) + "---|---|"]
        out7 = O + "/w7"
        for dname, bam in [("short", S), ("long", L)] + [tuple(x.split("=", 1)) for x in a.bam]:
            warm(bam)
            ref, rlen = max(refnames(bam), key=lambda x: x[1])
            link = O + "/w7_index.bam"
            if os.path.lexists(link):
                os.remove(link)
            os.symlink(os.path.abspath(bam), link)
            bed7 = O + "/w7.bed"
            rnd = random.Random(5)
            with open(bed7, "w") as f:
                for i, s in enumerate(sorted(rnd.randrange(0, rlen - 100_000) for _ in range(100))):
                    f.write("%s\t%d\t%d\tg%03d\n" % (ref, s, s + 20000 + (i % 7) * 5000, i))
            cmp7 = ["compare", "-i", bam, "-R", ref, "-A", "default", "-o", out7]
            tables = ["/intervals.tsv", "/reasons.tsv"]
            jobs = (("windows, 1 kb", ["depth", "-i", bam, "-o", out7, "-w", "1000"], [".win.stat.gz", ".chr.stat.gz"]),
                    ("windows, 100 bp", ["depth", "-i", bam, "-o", out7, "-w", "100"], [".win.stat.gz", ".chr.stat.gz"]),
                    ("windows, 1 kb, -bq 20", ["depth", "-i", bam, "-o", out7, "-w", "1000", "-bq", "20"], [".win.stat.gz", ".chr.stat.gz"]),
                    ("every position", ["depth", "-i", bam, "-o", out7, "-a", "-zlevel", "1"], [".site.gz", ".chr.stat.gz"]),
                    ("index", ["index", link], ["_index.bam.bai"]),
                    ("compare q=30,P, tracks", cmp7 + ["-B", "q=30,P", "-gz", "yes"], tables + ["/depth_delta.bedGraph.gz"]),
                    ("compare q=30,P, 1 kb", cmp7 + ["-B", "q=30,P", "-w", "1000", "-tracks", "none"], tables),
                    ("compare bq=20, 1 kb", cmp7 + ["-B", "bq=20", "-w", "1000", "-tracks", "none"], tables),
                    ("100 figures", ["plot", "-i", bam, "-b", bed7, "-o", out7], ["/*.depth.txt", "/*.svg"]))
            for jname, cmd, outs in jobs:
                for th in sorted(set(("1", T))):
                    rs, dg = {n: [] for n, _ in builds}, {}
                    for _ in range(a.reps):
                        for n, bp in builds:
                            shutil.rmtree(out7, ignore_errors=True)
                            rs[n].append(run([bp, cmd[0], "-t", th] + cmd[1:]))
                            if n not in dg:
                                files = [f for x in outs for f in sorted(glob.glob(out7 + x))]
                                dg[n] = [len(files)] + [textdigest(f) for f in files]
                    sm = {n: summary(r) for n, r in rs.items()}
                    same = all(d == dg["this"] for d in dg.values())
                    res["w7"]["%s, %s, t%s" % (dname, jname, th)] = dict(sm, same=same)
                    md.append("| %s | %s | %s | " % (dname, jname, th) +
                              " | ".join("%.2f (%.2f, %.0f)" % (sm[n]["wall"], sm[n]["cpu"], sm[n]["rss"]) for n, _ in builds) +
                              " | " + ", ".join("%.1f×" % (sm[n]["wall"] / sm["this"]["wall"]) for n, _ in builds[1:]) + " | %s |" % same)
                    print(md[-1], flush=True)
            # viewer: the whole chromosome, then other filters and windows
            steps = (("first view", {}), ("MAPQ >= 30", {"filter": {"excl": 1796, "mapq": 30}}), ("MAPQ >= 20", {"filter": {"excl": 1796, "mapq": 20}}),
                     ("100 bp windows", {"bin": 100}), ("against MAPQ >= 30", {"filterB": {"excl": 1796, "mapq": 30}, "thresholds": [10]}))
            tm = {n: {k: [] for k, _ in steps} for n, _ in builds}
            ans = {}
            for _ in range(a.reps):
                for n, bp in builds:
                    g = Gui(bp, [bam], 8896, int(T))
                    try:
                        for k, kw in steps:
                            body = {"files": g.ids, "mode": "region", "chrom": ref, "start": 0, "end": rlen, "bin": 1000, "px": 1200,
                                    "filter": {"excl": 1796}, "slot": "bench"}
                            body.update(kw)
                            t0 = time.perf_counter()
                            j = g.wait(g.api("/api/compare" if "filterB" in body else "/api/depth", body)["job"])
                            tm[n][k].append(time.perf_counter() - t0)
                            ans.setdefault(k, set()).add(json.dumps([[t["segs"], t.get("stats")] for t in j["result"]["tracks"]], sort_keys=True))
                    finally:
                        g.close()
            for k, _ in steps:
                v = {n: statistics.median(tm[n][k]) for n, _ in builds}
                res["w7"]["%s, viewer %s" % (dname, k)] = dict(v, same=len(ans[k]) == 1)
                md.append("| %s | viewer, whole %s: %s | %s | " % (dname, ref, k, T) + " | ".join("%.0f ms" % (1000 * v[n]) for n, _ in builds) +
                          " | " + ", ".join("%.1f×" % (v[n] / v["this"]) for n, _ in builds[1:]) + " | %s |" % (len(ans[k]) == 1))
                print(md[-1], flush=True)
        md += ["", "Medians; the builds take turns. Same output = equal text after decompression (viewer: equal results).", ""]
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)
    if a.md:
        open(a.md, "w").write("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
