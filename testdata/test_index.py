#!/usr/bin/env python3
"""An index that does not list everything must never change a result.

usage: test_index.py BIN [SAMTOOLS] [FILE.cram | FILE.bam ...]

The index of a CRAM or BAM file (testdata/cram/*, or the files given; only
copies are touched) is damaged in every way that leaves it readable: lines,
bins or chunks removed at the beginning, in the middle and at the end, all of
them removed, empty files, those of another file, wrong places. Each time the
depth of the whole file and of regions must be the one of the undamaged file,
or the program must refuse with exit code 1; the index file must stay as it
is, and the message and the manifest must say that it was not used. The
undamaged tables come from files with an index made afresh (by samtools if it
is given) and, for testdata/cram, from the same alignments as BAM. Correct
indexes, no index, an index made on purpose, files without alignments and the
viewer are tested as well.
"""
import glob, gzip, json, os, random, re, shutil, struct, subprocess, sys, tempfile, time, urllib.request, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.abspath(sys.argv[1])
rest = [os.path.abspath(x) for x in sys.argv[2:]]
SAMTOOLS = rest.pop(0) if rest and not rest[0].endswith((".bam", ".cram")) else None
D = tempfile.mkdtemp(prefix="test_index_")
ENV = dict(os.environ, DEPTHTRACE_LANG="zh", REF_PATH="/nonexistent", REF_CACHE="")
fails = checks = 0
rnd = random.Random(11)


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("FAIL " + msg, flush=True)
    return ok


def run(*a):
    return subprocess.run([BIN] + [str(x) for x in a], capture_output=True, text=True, env=ENV, cwd=D)


def must(*a):
    p = run(*a)
    if p.returncode:
        raise SystemExit("depthtrace %s\n%s" % (" ".join(map(str, a)), p.stderr))
    return p


def text(path):
    b = open(path, "rb").read()
    return gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b


def numbers(path):
    return b"".join(l for l in text(path).splitlines(True) if not l.startswith(b"#"))


# ---------------------------------------------------------------- the results

def results(x, regions):
    """Exit codes, messages and tables: the whole file, then the regions."""
    out, err = [], ""
    for a in (["-w", "500"], ["-b", regions]):
        for f in glob.glob(D + "/r.*"):
            os.remove(f)
        p = run("depth", "-i", x, "-o", D + "/r", *a)
        err += p.stderr
        out.append((p.returncode, [numbers(f) for f in sorted(glob.glob(D + "/r.*"))] if p.returncode == 0 else p.stderr))
    return out, err


def regions_of(x, path):
    """A BED file: the ends of every sequence, the middle, and all of it."""
    t = subprocess.run([BIN, "depth", "-i", x, "-stdout"], capture_output=True, text=True, env=ENV).stdout
    rows = [l.split("\t") for l in t.splitlines() if l and l[0] != "#"]
    with open(path, "w") as f:
        for r in rows[:40]:
            n = int(r[1])
            for s, e in ((0, n), (0, min(n, 300)), (n // 2, min(n // 2 + 500, n)), (max(n - 300, 0), n)):
                if s < e:
                    f.write("%s\t%d\t%d\t%s_%d\n" % (r[0], s, e, r[0], s))


def case(x, ix, data, want, regions, what, good=None):
    """The results with an index file of these bytes. good: True, the index
    is correct and must be used without a word; None: either."""
    with open(ix, "wb") as f:
        f.write(data)
    got, err = results(x, regions)
    ok = all(g[0] == 1 and len(g[1]) > 10 or g == w for g, w in zip(got, want))
    check(ok, "%s, %s: other results (exit %s) %s" % (os.path.basename(x), what, [g[0] for g in got], err[-400:]))
    check(open(ix, "rb").read() == data, "%s, %s: the index file was changed" % (os.path.basename(x), what))
    said = "没有使用索引" in err or any(g[0] == 1 for g in got)
    if good is not None:
        check(said != good, "%s, %s: message %r" % (os.path.basename(x), what, err[-400:]))
    return got, err


# ----------------------------------------------------------------------- CRAM

def crai(lines, how="gzip"):
    t = b"".join(l + b"\n" for l in lines)
    return gzip.compress(t) if how == "gzip" else t


def try_cram(src, want=None):
    x = D + "/" + os.path.basename(src)
    shutil.copy(src, x)
    ix = x + ".crai"
    if SAMTOOLS:
        subprocess.run([SAMTOOLS, "index", x, ix], check=True, env=ENV)
    else:
        must("index", x)
    lines = text(ix).split(b"\n")[:-1]
    name = os.path.basename(x)
    regions = D + "/regions.bed"
    regions_of(x, regions)
    base, err = results(x, regions)
    check(all(b[0] == 0 for b in base) and "索引" not in err, "%s: correct index: %s" % (name, err))
    if want is not None:
        check(base == want(regions), name + ": not what the BAM file gives")
    # no index: one is made and saved; an index made on purpose
    os.remove(ix)
    got, err = results(x, regions)
    check(got == base and "没有索引" in err and text(ix).split(b"\n")[:-1] == lines, "%s: without index: %s" % (name, err))
    must("index", x)
    check(text(ix).split(b"\n")[:-1] == lines, name + ": depthtrace index")
    v = [[int(y) for y in l.split(b"\t")] for l in lines]
    placed = [k for k in range(len(v)) if v[k][0] >= 0]
    # every line in turn, or some of a long index
    some = range(len(lines)) if len(lines) <= 24 else sorted({0, 1, len(lines) // 2, len(lines) - 2, len(lines) - 1} | set(rnd.sample(range(len(lines)), 6)))
    for k in some:
        case(x, ix, crai(lines[:k] + lines[k + 1:]), base, regions, "line %d of %d missing" % (k + 1, len(lines)), False if v[k][0] >= 0 else None)
    if placed:
        bad = [("first line only", crai(lines[:1]), False if len(placed) > 1 else None), ("last line only", crai(lines[-1:]), False if len(placed) > 1 else None),
               ("first half", crai(lines[:(len(lines) + 1) // 2]), None), ("empty file", b"", False), ("empty gzip file", gzip.compress(b""), False), ("one empty line", gzip.compress(b"\n"), False),
               ("gzip file cut", crai(lines)[:-12], False), ("text cut in a line", b"\n".join(lines)[:-3], None), ("no index at all", b"hello\tworld\n", False)]
        k = placed[len(placed) // 2]

        def but(i, n):  # one number of line k changed
            w = list(v[k])
            w[i] = n
            return crai(lines[:k] + ["\t".join(map(str, w)).encode()] + lines[k + 1:])
        bad += [("offset + 1", but(3, v[k][3] + 1), False), ("other sequence", but(0, v[k][0] + 1 if v[k][0] == 0 else v[k][0] - 1), False),
                ("place in the container + 1", but(4, v[k][4] + 1), False)]
        for what, data, good in bad:
            case(x, ix, data, base, regions, what, good)
        case(x, ix, but(5, os.path.getsize(x)), base, regions, "size behind the end of the file", False)
        # other forms of the same index
        w = lines[:]
        rnd.shuffle(w)
        for what, data in (("order changed", crai(w)), ("lines twice", crai(lines + lines)), ("plain text", crai(lines, "text")), ("line ends of Windows", crai([l + b"\r" for l in lines], "text"))):
            case(x, ix, data, base, regions, what, True)
    # the data file is cut, the index is complete
    if len(placed) > 1:
        b = open(x, "rb").read()
        with open(ix, "wb") as f:
            f.write(crai(lines))
        with open(x, "wb") as f:
            f.write(b[:v[placed[-1]][3]])
        p = run("depth", "-i", x, "-o", D + "/r")
        check(p.returncode == 1 and "没有下载或复制完整" in p.stderr, "%s: data cut: exit %d %s" % (name, p.returncode, p.stderr))
        with open(x, "wb") as f:
            f.write(b)
    with open(ix, "wb") as f:
        f.write(crai(lines))
    return x, ix, lines


# ------------------------------------------------------------------------ BAM

def read_index(b):
    """A .bai or .csi file as [[bins, linear index]], bins {n: [loffset, [chunk]]}."""
    if b[:2] == b"\x1f\x8b":
        b = gzip.decompress(b)
    csi, p = b[:4] == b"CSI\1", 4
    head = b"CSI\1"
    if csi:
        p = 16 + struct.unpack_from("<i", b, 12)[0]
        head = b[:p]
    n, = struct.unpack_from("<i", b, p)
    p += 4
    refs = []
    for _ in range(n):
        bins = {}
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
            bins[num] = [lo, [list(c[i:i + 2]) for i in range(0, 2 * m, 2)]]
            p += 4 + 16 * m
        lin = None
        if not csi:
            m, = struct.unpack_from("<i", b, p)
            lin = list(struct.unpack_from("<%dQ" % m, b, p + 4))
            p += 4 + 8 * m
        refs.append([bins, lin])
    return csi, head, refs, b[p:]


def write_index(csi, head, refs, tail):
    o = [head if csi else b"BAI\1", struct.pack("<i", len(refs))]
    for bins, lin in refs:
        o.append(struct.pack("<i", len(bins)))
        for num, (lo, ch) in bins.items():
            o.append(struct.pack("<I", num) + (struct.pack("<Q", lo) if csi else b"") + struct.pack("<i", len(ch)))
            o += [struct.pack("<2Q", *c) for c in ch]
        if not csi:
            o.append(struct.pack("<i", len(lin)) + struct.pack("<%dQ" % len(lin), *lin))
    b = b"".join(o) + tail
    return gzip.compress(b) if csi else b


def try_bam(src, csi=False):
    x = D + "/" + os.path.basename(src)
    shutil.copy(src, x)
    ix = x + (".csi" if csi else ".bai")
    for f in glob.glob(x + ".*"):
        os.remove(f)
    if SAMTOOLS:
        subprocess.run([SAMTOOLS, "index"] + (["-c"] if csi else []) + [x, ix], check=True, env=ENV)
    else:
        must("index", *(["-c"] if csi else []), x)
    data = open(ix, "rb").read()
    name = os.path.basename(x) + (" (CSI)" if csi else "")
    regions = D + "/regions.bed"
    regions_of(x, regions)
    base, err = results(x, regions)
    check(all(b[0] == 0 for b in base) and "没有使用" not in err, "%s: correct index: %s" % (name, err))
    os.remove(ix)
    got, err = results(x, regions)
    check(got == base and "没有索引" in err, "%s: without index: %s" % (name, err))
    for f in glob.glob(x + ".*"):
        os.remove(f)
    must("index", *(["-c"] if csi else []), x)
    got, err = results(x, regions)
    check(got == base and "没有使用" not in err, "%s: depthtrace index: %s" % (name, err))
    is_csi, head, refs, tail = read_index(data)
    meta = 37450
    if is_csi:
        depth, = struct.unpack_from("<i", head, 8)
        meta = ((1 << 3 * (depth + 1)) - 1) // 7 + 1

    def but(fn):
        r = [[{n: [lo, [list(c) for c in ch]] for n, (lo, ch) in bins.items()}, lin and list(lin)] for bins, lin in refs]
        fn(r)
        return write_index(is_csi, head, r, tail)
    check(gzip.decompress(but(lambda r: None)) == gzip.decompress(data) if is_csi else but(lambda r: None) == data, name + ": index written again")
    have = [t for t in range(len(refs)) if any(n != meta for n in refs[t][0])]

    def aligned(bins):  # does the bin hold more than unaligned reads? told by the results
        return None
    n = 0
    for t in have if len(have) <= 6 else [have[0], have[len(have) // 2], have[-1]]:
        def no_ref(r, t=t):
            r[t] = [{}, [] if not is_csi else None]
        case(x, ix, but(no_ref), base, regions, "nothing for sequence %d" % t, None)

        def no_bins(r, t=t):
            r[t][0] = {b: c for b, c in r[t][0].items() if b == meta}
        case(x, ix, but(no_bins), base, regions, "no bins for sequence %d" % t, None)
        nums = [b for b in refs[t][0] if b != meta]
        for b in nums if len(nums) <= 8 else rnd.sample(nums, 8):
            def no_bin(r, t=t, b=b):
                del r[t][0][b]
            case(x, ix, but(no_bin), base, regions, "bin %d of sequence %d missing" % (b, t))
            n += 1
            ch = refs[t][0][b][1]
            if len(ch) > 1:
                def no_chunk(r, t=t, b=b, k=rnd.randrange(len(ch))):
                    del r[t][0][b][1][k]
                case(x, ix, but(no_chunk), base, regions, "a chunk of bin %d missing" % b)
    if have:
        def none(r):
            for y in r:
                y[0], y[1] = {}, [] if not is_csi else None
        case(x, ix, but(none), base, regions, "no bins at all", False)
        case(x, ix, but(lambda r: r.pop()), base, regions, "a sequence less", False)
        case(x, ix, b"", base, regions, "empty file", False)
        case(x, ix, data[:len(data) * 2 // 3], base, regions, "index cut", False)
        case(x, ix, data[:3], base, regions, "three bytes", False)
        case(x, ix, b"BAM\1" + bytes(100), base, regions, "no index at all", False)

        def moved(r):
            for y in r:
                for lo, ch in y[0].values():
                    for c in ch:
                        c[0] += 5 << 16
        case(x, ix, but(moved), base, regions, "places moved", False)
        if not is_csi:
            def linear(r):
                y = r[have[0]][1]
                y[:] = [y[-1]] * len(y)
            case(x, ix, but(linear), base, regions, "linear index too high")
        # the data file is cut, the index is complete
        b = open(x, "rb").read()
        open(ix, "wb").write(data)
        last = max(c[1] for bins, _ in refs for m, (_, ch) in bins.items() if m != meta for c in ch) >> 16
        open(x, "wb").write(b[:last // 2])
        p = run("depth", "-i", x, "-o", D + "/r")
        check(p.returncode == 1, "%s: data cut: exit %d %s" % (name, p.returncode, p.stderr))
        open(x, "wb").write(b)
    open(ix, "wb").write(data)
    return x, ix


# --------------------------------------------------------------------- viewer

def viewer(x, ix, data):
    """A file with a bad index asks for a new one, which is then used."""
    open(ix, "wb").write(data)
    port = 18997
    p = subprocess.Popen([BIN, "gui", "-no-browser", "-p", str(port), "-t", "2", x], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=ENV)
    try:
        token = None
        for _ in range(200):
            token = re.search(r"token=([0-9a-f]+)", p.stdout.readline())
            if token:
                break
        time.sleep(0.3)

        def post(path, body=None):
            q = urllib.request.Request("http://127.0.0.1:%d%s" % (port, path), headers={"X-Token": token.group(1), "Content-Type": "application/json"},
                                       data=None if body is None else json.dumps(body).encode())
            return json.loads(urllib.request.urlopen(q, timeout=60).read())
        f = post("/api/info")["files"][0]
        check(f["index"] == "" and "没有使用索引" in f["indexNote"], "viewer: a bad index: %s" % f)
        j = post("/api/index", {"id": f["id"]})["job"]
        while post("/api/job?wait=2000&id=" + j)["state"] == "running":
            pass
        f = post("/api/info")["files"][0]
        check(f["index"] in ("CRAI", "BAI") and not f.get("indexNote"), "viewer: after making the index: %s" % f)
    finally:
        p.kill()
        p.wait()


def main():
    if rest:
        for f in rest:
            (try_cram if f.endswith(".cram") else try_bam)(f)
        print("%d checks, %d failures" % (checks, fails))
        return
    C = HERE + "/cram/"
    shutil.copy(C + "small.bam", D + "/same.bam")
    must("index", D + "/same.bam")

    def want(regions):
        return results(D + "/same.bam", regions)[0]
    for f in ("small.v31.cram", "small.v30.cram", "small.v21.cram", "small.multi.cram", "small.slices.cram"):
        x, ix, lines = try_cram(C + f, want)
    x = D + "/small.v31.cram"
    for f in ("none.cram", "unaligned.cram"):  # nothing to miss: also an empty index is right
        y, iy, lines = try_cram(C + f)
        base, _ = results(y, D + "/regions.bed")
        for data in (crai(lines), gzip.compress(b""), b""):
            case(y, iy, data, base, D + "/regions.bed", "%d bytes" % len(data), None if f[0] == "u" and data != crai(lines) else True)
    # slice headers that end before the reads (see index_gen.py): the index of
    # samtools, one of our own, and none
    shutil.copy(C + "spliced.bam", D)
    must("index", D + "/spliced.bam")
    y = D + "/spliced.cram"
    shutil.copy(C + "spliced.cram", y)
    with open(D + "/regions.bed", "w") as f:
        f.write("".join("g\t%d\t%d\tr%d\n" % (i, i + 500, i) for i in range(0, 30000, 500)))
    base, _ = results(D + "/spliced.bam", D + "/regions.bed")
    theirs = open(C + "spliced.cram.crai", "rb").read()
    _, err = case(y, y + ".crai", theirs, base, D + "/regions.bed", "index of samtools with short spans")
    check("剪接比对" in err, "spliced.cram: " + err)
    must("index", y)
    ours = open(y + ".crai", "rb").read()
    a, b = [[[int(n) for n in l.split(b"\t")] for l in gzip.decompress(z).splitlines()] for z in (theirs, ours)]
    check(len(a) == len(b) and all(q[:2] + q[3:] == r[:2] + r[3:] and q[2] <= r[2] for q, r in zip(a, b)) and a != b, "spliced.cram: our index")
    _, err = case(y, y + ".crai", ours, base, D + "/regions.bed", "our index", True)
    check("剪接比对" not in err, "spliced.cram, our index: " + err)
    os.remove(y + ".crai")
    check(results(y, D + "/regions.bed")[0] == base, "spliced.cram without index")
    # what the manifest says
    lines = text(x + ".crai").split(b"\n")[:-1]
    open(x + ".crai", "wb").write(crai(lines[:-3]))
    must("compare", "-i", x, "-R", "chrB", "-A", "default", "-B", "q=30", "-o", D + "/cmp")
    m = json.load(open(D + "/cmp/manifest.json"))["inputs"][0]
    check("index" not in m and "没有使用索引" in m.get("index_note", ""), "manifest: %s" % m)
    must("index", x)
    must("compare", "-i", x, "-R", "chrB", "-A", "default", "-B", "q=30", "-o", D + "/cmp2")
    m = json.load(open(D + "/cmp2/manifest.json"))["inputs"][0]
    check(m["index"]["kind"] == "CRAI" and "index_note" not in m, "manifest: %s" % m)
    check(numbers(D + "/cmp/totals.tsv") == numbers(D + "/cmp2/totals.tsv"), "compare with a bad index")
    viewer(x, x + ".crai", crai(lines[:2]))
    check(text(x + ".crai").split(b"\n")[:-1] == lines, "viewer: the index made on request")
    for csi in (False, True):
        try_bam(C + "small.bam", csi)
        try_bam(C + "restored.bam", csi)
    subprocess.run([sys.executable, HERE + "/scenario_gen.py", D + "/scen"], check=True, capture_output=True)
    for csi in (False, True):
        try_bam(D + "/scen/scenario.bam", csi)
    print("%d checks, %d failures" % (checks, fails))


main()
shutil.rmtree(D)
sys.exit(1 if fails else 0)
