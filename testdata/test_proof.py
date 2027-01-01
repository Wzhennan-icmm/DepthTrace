#!/usr/bin/env python3
"""An index whose numbers are wrong must never change a result.

usage: test_proof.py BIN [MUTATIONS] [SEED]

test_index.py takes things away from an index. Here everything is there, but
one number is wrong: the number of a bin, the beginning or end of a chunk, a
place of the linear index, an offset of a CSI bin, the sequence, start or span
of a line of a CRAM index; or the index is that of another file with blocks
and records of the same sizes. Each time the depths of the whole file and of
regions (each asked for on its own) must be the right ones. The program finds
out while it reads, makes a new index from the data and says so; the index
file stays as it is.

Reads that begin more than a block before a region and reach into it are
looked for only by -check-index full, which has to find every wrong number
that matters (see README).
"""
import collections, contextlib, gzip, json, os, random, re, shutil, struct, subprocess, sys, tempfile, time, urllib.parse, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import simbam
from simbam import Rec, BgzfWriter

BIN = os.path.abspath(sys.argv[1])
COUNT = int(sys.argv[2]) if len(sys.argv) > 2 else 60
rnd = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 5)
D = tempfile.mkdtemp(prefix="test_proof_")
ENV = dict(os.environ, DEPTHTRACE_LANG="zh", REF_PATH="/nonexistent", REF_CACHE="")
OLD = os.environ.get("OLD_VERSION") == "1"  # count only: a version without these checks
fails = checks = 0
tally = collections.defaultdict(lambda: [0, 0, 0])  # kind: cases, noticed, silently wrong


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("FAIL " + msg, flush=True)
    return ok


def run(*a):
    return subprocess.run([BIN] + [str(x) for x in a], capture_output=True, text=True, env=ENV, cwd=D)


def text(path):
    b = open(path, "rb").read()
    return gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b


# ------------------------------------------------------------------- the data

def write_bam(path, refs, recs, level=6, seed=1, block=65280, packed=False):
    """Records in the order given; returns their virtual offsets. Blocks begin
    with a record, as samtools writes them, or (packed) anywhere in one, as
    Picard does."""
    rng = random.Random(seed)
    w = BgzfWriter(path, block, level)
    head = b"@HD\tVN:1.6\tSO:coordinate\n" + b"".join(b"@SQ\tSN:%s\tLN:%d\n" % (n.encode(), l) for n, l in refs)
    b = b"BAM\1" + struct.pack("<i", len(head)) + head + struct.pack("<i", len(refs))
    for n, l in refs:
        b += struct.pack("<i", len(n) + 1) + n.encode() + b"\0" + struct.pack("<i", l)
    w.write(b)
    w.flush()
    at = []
    for r in recs:
        b = r.encode(rng)
        if len(w.buf) + len(b) > block and not packed:
            w.flush()
        at.append(w.tell())
        w.write(b)
    w.close()
    return at


def reads(refs, seed, shift=0):
    """Short reads, spliced ones, long ones, unaligned ones with a place, and
    stretches without any."""
    g = random.Random(seed)
    out = []
    for t, (name, n) in enumerate(refs):
        if t == 2:
            continue  # nothing here
        k = 0
        for lo, hi, step in ((3000, n // 3, 40), (n // 3 + 30000, n // 2, 300), (n // 2 + 1000, n // 2 + 1400, 2), (n * 3 // 4, n - 3000, 90)):
            p = lo
            while p < hi:
                k += 1
                u = g.random()
                q = min(p + shift, n - 200)
                cig = [(100, "M")]
                if u < 0.03:
                    cig = [(50, "M"), (g.randint(200, 40000), "N"), (50, "M")]
                elif u < 0.05:
                    cig = [(g.randint(2000, 15000), "M")]
                if q + sum(l for l, o in cig if o in "MN") > n:
                    cig = [(100, "M")]
                flag = 4 if u > 0.98 else 16 if u > 0.5 else 0
                out.append(Rec(t, q, "r%d_%06d" % (t, k), flag, 60, [] if flag & 4 else cig))
                p += g.randint(1, 2 * step)
    out.sort(key=lambda r: (r.ref, r.pos))
    for k in range(300):
        out.append(Rec(-1, -1, "u%06d" % k, 4, 0, []))
    return out


# ------------------------------------------------------------------ the index

def read_index(b):
    csi = b[:2] == b"\x1f\x8b"
    if csi:
        b = gzip.decompress(b)
    head, p = b[:4], 4
    if csi:
        p = 16 + struct.unpack_from("<i", b, 12)[0]
        head = b[:p]
    n, = struct.unpack_from("<i", b, p)
    p += 4
    refs = []
    for _ in range(n):
        bins = []
        k, = struct.unpack_from("<i", b, p)
        p += 4
        for _ in range(k):
            num, = struct.unpack_from("<I", b, p)
            p += 4
            lo = 0
            if csi:
                lo, = struct.unpack_from("<Q", b, p)
                p += 8
            m, = struct.unpack_from("<i", b, p)
            c = struct.unpack_from("<%dQ" % (2 * m), b, p + 4)
            bins.append([num, lo, [list(c[i:i + 2]) for i in range(0, 2 * m, 2)]])
            p += 4 + 16 * m
        lin = []
        if not csi:
            m, = struct.unpack_from("<i", b, p)
            lin = list(struct.unpack_from("<%dQ" % m, b, p + 4))
            p += 4 + 8 * m
        refs.append([bins, lin])
    return csi, head, refs, b[p:]


def write_index(csi, head, refs, tail):
    o = [head, struct.pack("<i", len(refs))]
    for bins, lin in refs:
        o.append(struct.pack("<i", len(bins)))
        for num, lo, ch in bins:
            o.append(struct.pack("<I", num) + (struct.pack("<Q", lo) if csi else b"") + struct.pack("<i", len(ch)))
            o += [struct.pack("<2Q", *c) for c in ch]
        if not csi:
            o.append(struct.pack("<i", len(lin)) + struct.pack("<%dQ" % len(lin), *lin))
    b = b"".join(o) + tail
    return gzip.compress(b) if csi else b


META = 37450


def mutate(index, voffs):
    """One wrong number; returns a new index and what was done."""
    csi, head, refs, tail = index
    r = [[[[n, lo, [list(c) for c in ch]] for n, lo, ch in bins], list(lin)] for bins, lin in refs]
    t = rnd.choice([t for t in range(len(r)) if any(b[0] != META for b in r[t][0])])
    bins, lin = r[t]
    b = rnd.choice([b for b in bins if b[0] != META])
    c = rnd.choice(b[2])
    kind = rnd.choice(["bin number", "bin number", "chunk begin", "chunk end", "offset", "offset", "two bins", "all bins of a sequence", "sequences"])
    if kind == "bin number":
        n = b[0]
        have = {x[0] for x in bins}
        for _ in range(50):
            m = rnd.choice([n + 1, n - 1, n + 8, n - 8, (n - 1) // 8, n * 8 + rnd.randint(1, 8), rnd.randint(4681, 4681 + 60), rnd.randint(0, 37448), n ^ 1 << rnd.randint(0, 15)])
            if 0 <= m < 37449 and m != n and m not in have:
                break
        else:
            return None, None
        b[0] = m
    elif kind == "chunk begin":
        c[0] = rnd.choice([v for v in voffs if v > c[0]][:rnd.choice([1, 5, 400])] or [c[0] + 1]) if rnd.random() < 0.7 else c[0] + rnd.choice([1, 50, 1 << 16, 1 << 20])
    elif kind == "chunk end":
        before = [v for v in voffs if v < c[1]]
        c[1] = rnd.choice(before[-rnd.choice([1, 5, 400]):]) if rnd.random() < 0.7 else c[1] - rnd.choice([1, 50, 1 << 16, 1 << 20])
        c[1] = max(c[1], 0)
    elif kind == "offset":  # linear index, or that of the bin
        if csi:
            v = b[1]
        else:
            w = rnd.randrange(len(lin))
            v = lin[w]
        n = rnd.choice([rnd.choice(voffs), v + 1, v + (1 << 16), rnd.choice([x for x in voffs if x > v][:rnd.choice([1, 5, 400])] or [v + 1]), v ^ 1 << rnd.randint(0, 40)])
        if csi:
            b[1] = n
        else:
            lin[w] = n
    elif kind == "two bins":
        x = rnd.choice([x for x in bins if x[0] != META])
        if x is b:
            return None, None
        x[0], b[0] = b[0], x[0]
    elif kind == "all bins of a sequence":
        k = rnd.choice([1, -1, 2, 5])
        for x in bins:
            if 4681 <= x[0] < META - 6:
                x[0] = max(4681, x[0] + k)
        if len({x[0] for x in bins}) < len(bins):
            return None, None
    else:
        u = rnd.randrange(len(r))
        if u == t:
            return None, None
        r[t], r[u] = r[u], r[t]
    return write_index(csi, head, r, tail), kind


# -------------------------------------------------------------------- results

def ask(x, *a):
    """The table and what was said."""
    p = run("depth", "-i", x, "-stdout", *a)
    return p.returncode, p.stdout, p.stderr


def queries(refs, n):
    qs = [("-w", "100")]
    for _ in range(n):
        name, l = rnd.choice([r for r in refs])
        w = min(rnd.choice([1, 100, 500, 3000, 20000]), l)
        a = rnd.randrange(l - w + 1)
        qs.append(("-R", "%s:%d-%d" % (name, a + 1, a + w), "-w", str(max(w // 20, 1))))
    name, l = refs[rnd.randrange(len(refs))]
    qs.append(("-R", name, "-w", "100"))
    return qs


def try_index(x, ix, data, truth, what, kind, full=True):
    """All queries with an index file of these bytes."""
    with open(ix, "wb") as f:
        f.write(data)
    silent, noticed = [], False
    for q, want in truth.items():
        code, got, err = ask(x, *q)
        said = "索引" in err
        noticed = noticed or said
        if code == 0 and got != want or code != 0 and OLD is False:
            silent.append((q, code, said, err[-300:]))
    if silent and os.environ.get("STOP"):
        print("kept: %s, %s: %s" % (D, what, silent))
        os._exit(1)
    t = tally[kind]
    t[0] += 1
    t[1] += noticed
    t[2] += bool(silent)
    if silent and not OLD:  # is it one of the reads that nobody promised to find?
        ok = True
        for q, code, said, err in silent:
            code, got, err2 = ask(x, "-check-index", "full", *q)
            ok = ok and code == 0 and got == truth[q] and "没有使用索引" in err2
        check(ok, "%s: -check-index full does not help: %s" % (what, silent[0]))
    if not OLD:
        check(open(ix, "rb").read() == data, what + ": the index file was changed")
    return silent, noticed


def bam_cases(name, refs, recs, csi, n, **opt):
    x = "%s/%s%s.bam" % (D, name, "_csi" if csi else "")
    voffs = write_bam(x, refs, recs, **opt)
    ix = x + (".csi" if csi else ".bai")
    p = run("index", *(["-c"] if csi else []), x)
    if p.returncode:
        raise SystemExit(p.stderr)
    good = open(ix, "rb").read()
    index = read_index(good)
    lost = []
    done = 0
    while done < n:
        if done % 20 == 0:
            with open(ix, "wb") as f:
                f.write(good)
            truth = {}
            for q in queries(refs, 6):
                code, got, err = ask(x, *q)
                check(code == 0 and "索引" not in err, "%s: right index: %s %s" % (name, q, err))
                truth[q] = got
        data, kind = mutate(index, voffs)
        if data is None:
            continue
        done += 1
        silent, _ = try_index(x, ix, data, truth, "%s%s, %s %d" % (name, " (CSI)" if csi else "", kind, done), kind)
        lost += [(kind, done, s) for s in silent]
    return lost


def mutate_crai(lines):
    v = [list(map(int, l.split(b"\t"))) for l in lines]
    placed = [k for k in range(len(v)) if v[k][0] >= 0]
    k = rnd.choice(placed)
    kind = rnd.choice(["sequence", "start", "start", "span", "span", "container", "slice", "size", "two lines", "all starts"])
    x = v[k]
    if kind == "sequence":
        x[0] = max(0, x[0] + rnd.choice([-1, 1]))
    elif kind == "start":
        x[1] = max(0, x[1] + rnd.choice([-1000, -1, 1, 10, 300, x[2] // 2, x[2], 10 ** 6]))
    elif kind == "span":
        x[2] = max(0, x[2] + rnd.choice([-1, -20, -300, -x[2] // 2, -x[2], 1, 1000]))
    elif kind == "container":
        x[3] += rnd.choice([-1, 1, 100])
    elif kind == "slice":
        x[4] += rnd.choice([-1, 1, 100])
    elif kind == "size":
        x[5] = max(1, x[5] + rnd.choice([-1, 1, 100]))
    elif kind == "two lines":
        y = v[rnd.choice(placed)]
        x[:3], y[:3] = y[:3], x[:3]
    else:
        d = rnd.choice([100, 1000, -100])
        for y in v:
            if y[0] >= 0:
                y[1] = max(1, y[1] + d)
    new = [b"\t".join(b"%d" % n for n in y) for y in v]
    return (None, None) if new == lines else (gzip.compress(b"".join(l + b"\n" for l in new)), "CRAI: " + kind)


def cram_cases(src, n):
    x = D + "/" + os.path.basename(src)
    shutil.copy(src, x)
    ix = x + ".crai"
    p = run("index", x)
    if p.returncode:
        raise SystemExit(p.stderr)
    good = open(ix, "rb").read()
    lines = gzip.decompress(good).splitlines()
    code, got, err = ask(x)
    refs = [(l.split("\t")[0], int(l.split("\t")[1])) for l in got.splitlines() if l[0] != "#"]
    refs = [r for r in refs if r[1] > 20000] or refs
    lost, done = [], 0
    while done < n:
        if done % 20 == 0:
            with open(ix, "wb") as f:
                f.write(good)
            truth = {}
            for q in queries(refs, 5):
                code, got, err = ask(x, *q)
                check(code == 0 and "索引" not in err, "%s: right index: %s %s" % (x, q, err))
                truth[q] = got
        data, kind = mutate_crai(lines)
        if data is None:
            continue
        done += 1
        silent, _ = try_index(x, ix, data, truth, "%s, %s %d" % (os.path.basename(src), kind, done), kind)
        lost += [(kind, done, q) for q in silent]
    return lost


def commands():
    """Every command that reads alignments, the index command, the manifest
    and the viewer, with the index of another file (one read each)."""
    one = [("chr1", 3000000), ("chr2", 100000)]
    for k, p in (("x", 1000000), ("y", 2000000)):
        write_bam("%s/%s.bam" % (D, k), one, [Rec(0, p, "read1", 0, 60, [(100, "M")])])
        run("index", "%s/%s.bam" % (D, k))
        run("index", "-c", "%s/%s.bam" % (D, k))
    x = D + "/x.bam"
    right = {e: open(x + e, "rb").read() for e in (".bai", ".csi")}
    wrong = {e: open(D + "/y.bam" + e, "rb").read() for e in (".bai", ".csi")}

    def put(bai, csi):
        for e, b in ((".bai", bai), (".csi", csi)):
            if os.path.exists(x + e):
                os.remove(x + e)
            if b is not None:
                open(x + e, "wb").write(b)

    def files():
        return {e: open(x + e, "rb").read() if os.path.exists(x + e) else None for e in (".bai", ".csi")}
    with open(D + "/t.bed", "w") as f:
        f.write("chr1\t1000000\t1000100\tread\nchr1\t500000\t500100\tnothing\nchr2\t0\t1000\tempty\n")
    with open(D + "/s.tsv", "w") as f:
        f.write("%s\tone\n%s\ttwo\n" % (x, D + "/y.bam"))
    R = ["-R", "chr1:900,001-1,100,000"]
    tasks = {"depth": ["depth", "-i", x, "-b", D + "/t.bed", "-o", D + "/o/d"], "sites": ["depth", "-i", x, "-S", "-o", D + "/o/d"],
             "compare": ["compare", "-i", x, *R, "-A", "default", "-B", "q=61", "-evidence", "-o", D + "/o/c"],
             "scan": ["scan", "-i", x, *R, "-P", "default", "-vary", "q=10,61", "-T", "1", "-o", D + "/o/s"],
             "cohort": ["cohort", "-l", D + "/s.tsv", "-b", D + "/t.bed", "-T", "1", "-o", D + "/o/h"],
             "bamdiff": ["bamdiff", "-1", x, "-2", D + "/y.bam", "-R", "chr1:900,001-2,100,000", "-o", D + "/o/b"],
             "plot": ["plot", "-i", x, *R, "-o", D + "/o/p.svg"]}

    def outputs(a):
        shutil.rmtree(D + "/o", ignore_errors=True)
        os.mkdir(D + "/o")
        p = run(*a)
        out = {}
        for r, _, fs in os.walk(D + "/o"):
            for f in fs:
                if "manifest" not in f and not f.endswith(".html"):
                    out[os.path.relpath(r + "/" + f, D + "/o")] = text(r + "/" + f)
        return p.returncode, out, p.stderr
    for name, a in tasks.items():
        put(right[".bai"], None)
        want = outputs(a)
        check(want[0] == 0 and "索引" not in want[2] and len(want[1]) > 0, "%s: right index: %s" % (name, want[2]))
        for what, i in (("BAI", (wrong[".bai"], None)), ("CSI", (None, wrong[".csi"])), ("CSI, right BAI", (right[".bai"], wrong[".csi"])), ("both", (wrong[".bai"], wrong[".csi"]))):
            put(*i)
            before = files()
            got = outputs(a)
            check(got[:2] == want[:2] and "对不上" in got[2], "%s, wrong %s: %s" % (name, what, got[2] if got[1] == want[1] else "other results; " + got[2]))
            check(files() == before, "%s, wrong %s: index files written: %s" % (name, what, {e: b and len(b) for e, b in files().items()}))
    # evidence and replay read the regions again
    put(right[".bai"], None)
    outputs(tasks["compare"])
    shutil.copytree(D + "/o/c", D + "/keep")
    put(wrong[".bai"], None)
    p = run("evidence", "-manifest", D + "/keep/manifest.json", "-o", D + "/ev.tsv")
    check(p.returncode == 0 and "对不上" in p.stderr and text(D + "/ev.tsv").count(b"read1") == 1, "evidence: %s" % p.stderr)
    p = run("figure", "-manifest", D + "/keep/manifest.json", "-T", "1", "-o", D + "/fig.svg")
    check(p.returncode == 0 and "对不上" in p.stderr, "figure: %s" % p.stderr)
    p = run("intervals", "-manifest", D + "/keep/manifest.json", "-T", "1", "-state", "below", "-o", D + "/iv.bed", "-evidence", D + "/iv.tsv")
    check(p.returncode == 0 and "对不上" in p.stderr and text(D + "/iv.tsv").count(b"read1") == 1, "intervals: %s" % p.stderr)
    p = run("replay", "-manifest", D + "/keep/manifest.json", "-o", D + "/again")
    check(p.returncode == 0 and "对不上" in p.stderr, "replay: exit %d, %s" % (p.returncode, p.stderr))
    # standard output is not written twice
    put(wrong[".bai"], None)
    p = run("depth", "-i", x, "-w", "1000", "-stdout")
    put(right[".bai"], None)
    check(p.stdout == run("depth", "-i", x, "-w", "1000", "-stdout").stdout and p.stdout.count("#Chr") == 1, "standard output after a wrong index")
    # what the manifest says
    m = {}
    for what, i, opt in (("right", (right[".bai"], None), []), ("full", (right[".bai"], right[".csi"]), ["-check-index", "full"]), ("wrong", (right[".bai"], wrong[".csi"]), []),
                         ("wrong, full", (wrong[".bai"], None), ["-check-index", "full"]), ("none", (None, None), [])):
        put(*i)
        p = run("depth", "-i", x, "-o", D + "/m", "-manifest", D + "/m.json", *opt)
        m[what] = json.load(open(D + "/m.json"))["inputs"][0]
        check(p.returncode == 0, "manifest, %s: %s" % (what, p.stderr))
    u = {k: v["index_use"] for k, v in m.items()}
    check(u["right"] == dict(kind="BAI", source="file", path=x + ".bai", memory_only=False, check="quick") and m["right"]["index"]["path"] == x + ".bai", "manifest: %s" % u["right"])
    check(u["full"] == dict(kind="CSI", source="file", path=x + ".csi", memory_only=False, check="full"), "manifest: %s" % u["full"])
    check(u["wrong"]["path"] == x + ".bai" and u["wrong"]["source"] == "file" and [r["path"] for r in u["wrong"]["rejected"]] == [x + ".csi"] and "对不上" in u["wrong"]["rejected"][0]["reason"], "manifest: %s" % u["wrong"])
    check(u["wrong, full"]["source"] == "data" and u["wrong, full"]["memory_only"] and "index" not in m["wrong, full"] and len(u["wrong, full"]["rejected"]) == 1, "manifest: %s" % u["wrong, full"])
    check(u["none"] == dict(kind="BAI", source="data", path=x + ".bai", memory_only=False), "manifest: %s" % u["none"])
    # the index command: other wrong files are renewed, right ones stay
    put(None, wrong[".csi"])
    p = run("index", x)
    check(p.returncode == 0 and files() == right and "已一并更新" in p.stderr, "index with a wrong CSI: %s" % p.stderr)
    p = run("index", x)
    check(p.returncode == 0 and files() == right and "更新" not in p.stderr, "index with a right CSI: %s" % p.stderr)
    put(wrong[".bai"], right[".csi"])
    p = run("index", "-c", x)
    check(p.returncode == 0 and files() == right, "index -c with a wrong BAI: %s" % p.stderr)
    p = run("index", "-check", x)
    check(p.returncode == 0 and p.stderr.count("全部记录相符") == 2, "index -check: %s" % p.stderr)
    put(wrong[".bai"], right[".csi"])
    p = run("index", "-check", x)
    check(p.returncode == 1 and p.stderr.count("不符") == 1 and p.stderr.count("全部记录相符") == 1 and files()[".bai"] == wrong[".bai"], "index -check with a wrong BAI: %s" % p.stderr)
    # the viewer makes a new index by itself and says so
    port, token = 18996, None

    @contextlib.contextmanager
    def viewer():
        nonlocal token
        g = subprocess.Popen([BIN, "gui", "-no-browser", "-p", str(port), "-t", "2", x], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=ENV)
        try:
            for _ in range(200):
                m = re.search(r"token=([0-9a-f]+)", g.stdout.readline())
                if m:
                    break
            token = m.group(1)
            time.sleep(0.3)
            yield ask_gui("/api/info")["files"][0]
        finally:
            g.kill()
            g.wait()

    def ask_gui(path, body=None, raw=False):
        q = urllib.request.Request("http://127.0.0.1:%d%s" % (port, path), headers={"X-Token": token, "Content-Type": "application/json"}, data=None if body is None else json.dumps(body).encode())
        b = urllib.request.urlopen(q, timeout=60).read()
        return b if raw else json.loads(b)

    def job(path, body):
        j = ask_gui(path, body)["job"]
        while True:
            r = ask_gui("/api/job?wait=2000&id=" + j)
            if r["state"] != "running":
                return r
    view = {"mode": "region", "chrom": "chr1", "start": 900000, "end": 1100000, "bin": 100, "px": 1000, "filter": {"excl": 1796}, "slot": "t"}
    put(wrong[".bai"], None)
    with viewer() as f:
        check(f["index"] == "BAI" and not f.get("indexNote") and not f["misfit"], "viewer: %s" % f)
        for k in range(2):
            r = job("/api/depth", dict(view, files=[f["id"]]))
            check(r["state"] == "done" and r["result"]["tracks"][0]["stats"]["total"] == 100, "viewer: %s" % str(r)[:300])
            check(("files" in r) == (k == 0), "viewer: files %s" % r.get("files"))
        f = ask_gui("/api/info")["files"][0]
        check(f["index"] == "BAI" and not f["indexPath"] and "没有使用索引" in f["indexNote"], "viewer: %s" % f)
        check(files()[".bai"] == wrong[".bai"], "viewer: the index file was changed")
    # a wrong index found by an export or a comparison
    for what in ("export", "gzip", "compare", "evidence"):
        with viewer() as f:
            view["files"] = [f["id"]]
            both = dict(view, filterB={"excl": 1796, "mapq": 61}, thresholds=[1])
            if what in ("export", "gzip"):
                b = ask_gui("/api/export?q=" + urllib.parse.quote(json.dumps(dict(view, format="site", gzip=what == "gzip", header=True))), raw=True)
                b = gzip.decompress(b) if what == "gzip" else b
                check(len(b.splitlines()) == 101 and b"ERROR" not in b, "viewer, %s: %s" % (what, b[:200]))
            elif what == "compare":
                r = job("/api/compare", both)
                check(r["state"] == "done" and r["result"]["compare"][0]["sumA"] == 100 and "files" in r, "viewer, compare: %s" % str(r)[:300])
            else:
                r = ask_gui("/api/evidence", both)
                check(r["total"] == 1 and r["sumA"] == 100, "viewer, evidence: %s" % str(r)[:300])
    # an index that is seen to be wrong when the file is opened: the page asks for a new one in memory
    put(b"BAI\1" + struct.pack("<iii", 1, 0, 0), None)
    before = files()
    with viewer() as f:
        check(f["index"] == "" and f["misfit"] and "没有使用索引" in f["indexNote"], "viewer, no use: %s" % f)
        r = job("/api/index", {"id": f["id"], "memory": True})
        h = r.get("result") or {}
        check(r["state"] == "done" and h["index"] == "BAI" and not h["indexPath"] and not h["misfit"] and "没有使用索引" in h["indexNote"] and "只在内存中" in h["indexNote"], "viewer, in memory: %s" % r)
        check(files() == before, "viewer, in memory: files changed")
        r = job("/api/depth", dict(view, files=[f["id"]]))
        check(r["state"] == "done" and r["result"]["tracks"][0]["stats"]["total"] == 100 and "files" not in r, "viewer, in memory: %s" % str(r)[:300])
        r = job("/api/index", {"id": f["id"]})  # on request the file is renewed
        check(r["state"] == "done" and r["result"]["indexPath"] == x + ".bai" and files()[".bai"] == right[".bai"], "viewer, new file: %s" % r)


def main():
    refs = [("chrA", 400000), ("chrB", 250000), ("chrC", 100000), ("chrD", 90000)]
    # two files with one read each: the case of a test report
    one = [("chr1", 3000000)]
    for csi in (False, True):
        for k, p in (("a", 1000000), ("b", 2000000)):
            write_bam("%s/%s.bam" % (D, k), one, [Rec(0, p, "read1", 0, 60, [(100, "M")])])
            run("index", *(["-c"] if csi else []), "%s/%s.bam" % (D, k))
        e = ".csi" if csi else ".bai"
        check(os.path.getsize(D + "/a.bam") == os.path.getsize(D + "/b.bam"), "the two files differ in size")
        truth = {}
        for q in (("-w", "1000"), ("-R", "chr1:1,000,001-1,000,100", "-a"), ("-R", "chr1:1000050-1000060", "-a"), ("-R", "chr1:2,000,001-2,000,100", "-a"), ("-R", "chr1:5000-9000", "-w", "100")):
            code, got, err = ask(D + "/a.bam", *q)
            check(code == 0 and "索引" not in err, "one read: %s" % err)
            truth[q] = got
        s, _ = try_index(D + "/a.bam", D + "/a.bam" + e, open(D + "/b.bam" + e, "rb").read(), truth, "index of the other file" + e, "another file")
        if not OLD:
            check(not s, "index of the other file%s: %s" % (e, s))
        for f in ("a", "b"):
            os.remove("%s/%s.bam%s" % (D, f, e))
    if not OLD:
        commands()
    lost = []
    for csi in (False, True):
        lost += bam_cases("mixed", refs, reads(refs, 3), csi, COUNT)
        lost += bam_cases("packed", refs, reads(refs, 5), csi, COUNT // 2, packed=True, block=9000)
        # blocks of the same sizes, all reads elsewhere: not compressed
        for shift in (0, 5000):
            y = "%s/s%d.bam" % (D, shift)
            write_bam(y, refs, reads(refs, 4, shift), level=0)
            run("index", *(["-c"] if csi else []), y)
        e = ".csi" if csi else ".bai"
        truth = {q: ask(D + "/s0.bam", *q)[1] for q in queries(refs, 25)}
        s, _ = try_index(D + "/s0.bam", D + "/s0.bam" + e, open(D + "/s5000.bam" + e, "rb").read(), truth, "index of a similar file" + e, "another file")
        lost += [("another file", e, x) for x in s]
    for f in ("small.v31.cram", "small.v30.cram", "small.v21.cram", "small.multi.cram", "small.slices.cram", "spliced.cram"):
        lost += cram_cases(HERE + "/cram/" + f, COUNT // 2)
    for k, (n, seen, bad) in sorted(tally.items()):
        print("%-24s %5d cases, %5d noticed, %4d with a wrong result%s" % (k, n, seen, bad, "" if OLD else " without -check-index full"))
    for l in lost[:12]:
        print("  not noticed:", l)
    print("%d checks, %d failures" % (checks, fails))


main()
if os.environ.get("KEEP"):
    print(D)
else:
    shutil.rmtree(D)
sys.exit(1 if fails else 0)
