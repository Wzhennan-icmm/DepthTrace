#!/usr/bin/env python3
"""Benchmark workloads from the v2 roadmap (section 4).

usage: workloads.py NAME=BIN[,NAME=BIN...] SHORT.bam LONG.bam OUTDIR [--reps 3] [--only a,b] [--json out.json]

Several builds are compared with interleaved runs (A B A B ...), so that
drifts in machine speed affect them alike. Command-line workloads report
the median wall time, CPU time and peak RSS of --reps runs (warm page
cache). The viewer workloads start `BIN gui` and time a sequence of
adjacent views through the HTTP API.
"""
import argparse, json, os, random, re, shutil, statistics, subprocess, sys, time, urllib.request


def run(cmd):
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    _, st, ru = os.wait4(p.pid, 0)
    dt = time.perf_counter() - t0
    err = p.stderr.read().decode(errors="replace")
    p.stderr.close()
    if st != 0:
        raise SystemExit("failed: %s\n%s" % (" ".join(cmd), err[-2000:]))
    return dt, ru.ru_utime + ru.ru_stime, ru.ru_maxrss / 1024, err


def beds(out, short_len, long_len):
    rnd = random.Random(5)
    p = {}
    p["dispersed"] = os.path.join(out, "dispersed.bed")
    with open(p["dispersed"], "w") as f:
        for s in sorted(rnd.randrange(0, short_len - 200) for _ in range(20000)):
            f.write("chr1\t%d\t%d\n" % (s, s + 150))
    p["overlap"] = os.path.join(out, "overlap.bed")
    with open(p["overlap"], "w") as f:
        for i in range(5000):
            s = 5_000_000 + i * 400
            f.write("chr1\t%d\t%d\tt%d\n" % (s, s + 2000, i))
    p["plot_sr"] = os.path.join(out, "plot_sr.bed")
    with open(p["plot_sr"], "w") as f:
        for i, s in enumerate(sorted(rnd.randrange(0, short_len - 30000) for _ in range(100))):
            f.write("chr1\t%d\t%d\tg%03d\n" % (s, s + 20000, i))
    p["plot_lr"] = os.path.join(out, "plot_lr.bed")
    with open(p["plot_lr"], "w") as f:
        for i, s in enumerate(sorted(rnd.randrange(0, long_len - 60000) for _ in range(30))):
            f.write("chrL\t%d\t%d\tl%02d\n" % (s, s + 50000, i))
    return p


class Gui:
    def __init__(self, binary, files, port, threads):
        self.port = port
        self.p = subprocess.Popen([binary, "gui", "-no-browser", "-p", str(port), "-t", str(threads)] + files,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        self.token = None
        for _ in range(100):
            line = self.p.stdout.readline()
            m = re.search(r"token=([0-9a-f]+)", line)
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

    def view(self, chrom, s, e, px=1200, flt=None):
        body = {"files": self.ids, "mode": "region", "chrom": chrom, "start": s, "end": e, "bin": 1, "px": px,
                "filter": flt or {"excl": 1796}, "slot": "bench"}
        t0 = time.perf_counter()
        job = self.api("/api/depth", body)["job"]
        while True:
            j = self.api("/api/job?id=%s&wait=5000" % job)
            if j["state"] == "done":
                return time.perf_counter() - t0
            if j["state"] != "running":
                raise RuntimeError(j)

    def close(self):
        self.p.terminate()
        self.p.wait()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bins")
    ap.add_argument("short")
    ap.add_argument("long")
    ap.add_argument("out")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--only", default="")
    ap.add_argument("--json", default="")
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    bins = dict(x.split("=", 1) for x in a.bins.split(","))
    S, L, O, T = a.short, a.long, a.out, str(a.threads)
    bd = beds(O, 20_000_000, 10_000_000)
    B = "{BIN}"
    two = [[B, "depth", "-i", S, "-o", O + "/two_a", "-w", "1000", "-t", T],
           [B, "depth", "-i", S, "-o", O + "/two_b", "-w", "1000", "-q", "30", "-P", "-t", T]]
    cli = [
        ("sr_chr_t1", [[B, "depth", "-i", S, "-o", O + "/c", "-t", "1"]]),
        ("sr_chr", [[B, "depth", "-i", S, "-o", O + "/c", "-t", T]]),
        ("sr_win1k", [[B, "depth", "-i", S, "-o", O + "/w", "-w", "1000", "-t", T]]),
        ("lr_chr_t1", [[B, "depth", "-i", L, "-o", O + "/lc", "-t", "1"]]),
        ("lr_chr", [[B, "depth", "-i", L, "-o", O + "/lc", "-t", T]]),
        ("lr_win1k", [[B, "depth", "-i", L, "-o", O + "/lw", "-w", "1000", "-t", T]]),
        ("sr_bed_dispersed", [[B, "depth", "-i", S, "-o", O + "/bd", "-b", bd["dispersed"], "-t", T]]),
        ("sr_bed_overlap", [[B, "depth", "-i", S, "-o", O + "/bo", "-b", bd["overlap"], "-t", T]]),
        ("sr_site_all", [[B, "depth", "-i", S, "-o", O + "/site", "-a", "-t", T]]),
        ("sr_plot_batch", [[B, "plot", "-i", S, "-b", bd["plot_sr"], "-w", "1000", "-o", O + "/plots_sr", "-t", T]]),
        ("lr_plot_batch", [[B, "plot", "-i", L, "-b", bd["plot_lr"], "-w", "2000", "-o", O + "/plots_lr", "-t", T]]),
        ("sr_two_policies_2runs", two),
    ]
    extra = {}  # per-build extra workloads, e.g. compare (new builds only)
    for bn, bp in bins.items():
        if "compare" in subprocess.run([bp, "-h"], capture_output=True, text=True).stderr:
            extra.setdefault("sr_two_policies_compare", {})[bn] = [[B, "compare", "-i", S, "-R", "chr1", "-A", "default",
                                                                  "-B", "q=30,P", "-w", "1000", "-o", O + "/cmp", "-t", T]]
    only = set(x for x in a.only.split(",") if x)
    res = {bn: {} for bn in bins}
    subprocess.run(["cat", S, L], stdout=subprocess.DEVNULL)
    work = [(name, {bn: cmds for bn in bins}) for name, cmds in cli] + list(extra.items())
    for name, per in work:
        if only and name not in only:
            continue
        runs = {bn: [] for bn in per}
        for _ in range(a.reps):
            for bn, cmds in per.items():
                for d in ("plots_sr", "plots_lr", "cmp"):
                    shutil.rmtree(os.path.join(O, d), ignore_errors=True)
                w = c = r = 0.0
                for cmd in cmds:
                    dt, cpu, rss, _ = run([bins[bn] if x == B else x for x in cmd])
                    w, c, r = w + dt, c + cpu, max(r, rss)
                runs[bn].append((w, c, r))
        for bn, rr in runs.items():
            res[bn][name] = dict(wall=statistics.median(x[0] for x in rr), cpu=statistics.median(x[1] for x in rr),
                                 rss=max(x[2] for x in rr), runs=[round(x[0], 3) for x in rr])
            print("%-24s %-6s wall %6.2f s  cpu %6.2f s  rss %5.0f MB  %s" % (name, bn, res[bn][name]["wall"], res[bn][name]["cpu"],
                                                                           res[bn][name]["rss"], res[bn][name]["runs"]), flush=True)
    # viewer: adjacent shifts of a 500-kb view, then the same views again
    for name, paths, chrom, start in (("gui_pan_sr", [S], "chr1", 3_000_000), ("gui_pan_lr", [L], "chrL", 3_000_000),
                                      ("gui_pan_sr_x4", [S, S, S, S], "chr1", 9_000_000)):
        if only and name not in only:
            continue
        for rep in range(a.reps):
            for bn, bp in bins.items():
                g = Gui(bp, paths, 8890, a.threads)
                try:
                    views = [(start + i * 125_000, start + i * 125_000 + 500_000) for i in range(12)]
                    first = [g.view(chrom, s, e) for s, e in views]
                    again = [g.view(chrom, s, e, flt={"excl": 1796, "mapq": 1}) for s, e in views]  # new filter
                finally:
                    g.close()
                res[bn].setdefault(name, []).append((sum(first), statistics.median(first), sum(again), statistics.median(again)))
        for bn in bins:
            rr = res[bn][name]
            f, fp, g2, gp = (statistics.median(x[i] for x in rr) for i in range(4))
            res[bn][name] = dict(first_total=f, first_p50=fp, refilter_total=g2, refilter_p50=gp)
            print("%-24s %-6s 12 shifted views %.2f s (p50 %.0f ms); same views, new filter %.2f s (p50 %.0f ms)" % (
                name, bn, f, 1000 * fp, g2, 1000 * gp), flush=True)
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
