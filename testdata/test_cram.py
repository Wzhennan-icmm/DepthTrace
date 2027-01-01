#!/usr/bin/env python3
"""CRAM input gives what the same alignments give as BAM, in every command.

usage: test_cram.py BIN SAMTOOLS [FILE.cram=REF.fa ... | DIR ...]

Without files: simulated alignments (scenario_gen.py and cram_gen.py) are
written as CRAM in several layouts by samtools and turned back into BAM, so
that both hold the same records. depth, compare, evidence, scan, cohort,
bamdiff, plot, replay and the viewer must agree on both; the index must be the
one samtools writes; missing, wrong and damaged input must be refused with a
clear message. With files: the same for real data, and every position is
compared with `samtools depth`. In a directory (fetch_real.sh makes DIR/cram)
every CRAM file is taken, with the FASTA file there that has its sequences.
"""
import gzip, hashlib, json, os, re, shutil, struct, subprocess, sys, tempfile, time, urllib.error, urllib.request, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
BIN, S = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
FILES = [x.split("=", 1) for x in sys.argv[3:] if "=" in x]
ENV = dict(os.environ, REF_PATH="/nonexistent", REF_CACHE="", DEPTHTRACE_LANG="zh")
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("FAIL " + msg, flush=True)
    return ok


def run(*a, env=None, cwd=None):
    return subprocess.run([BIN] + [str(x) for x in a], capture_output=True, text=True, env=env or ENV, cwd=cwd)


def cli(*a, **k):
    p = run(*a, **k)
    if p.returncode != 0:
        raise SystemExit("depthtrace %s\n%s" % (" ".join(map(str, a)), p.stderr))
    return p


def sam(*a, **k):
    return subprocess.run([S] + [str(x) for x in a], check=True, capture_output=True, env=ENV, **k).stdout


def text(path):
    with (gzip.open if path.endswith(".gz") else open)(path, "rb") as f:
        return f.read()


def numbers(path):
    """A table without the comment lines (they name the input)."""
    return b"".join(l for l in text(path).splitlines(True) if not l.startswith((b"#", b"track")))


def same_dirs(a, b, what, skip=("manifest.json", "replay_report.json"), drop=()):
    """The files of two result directories hold the same rows."""
    la, lb = sorted(os.listdir(a)), sorted(os.listdir(b))
    check(la == lb, "%s: files %s and %s" % (what, la, lb))
    for f in la:
        if f in skip or f not in lb or os.path.isdir(a + "/" + f):
            continue
        x, y = text(a + "/" + f), text(b + "/" + f)
        if drop:
            head = [l for l in x.splitlines() if l.startswith(b"#")]
            cols = head[-1][1:].split(b"\t") if head else []
            cut = [i for i, c in enumerate(cols) if c.decode() in drop]
            strip = lambda t: [[v for i, v in enumerate(l.split(b"\t")) if i not in cut] for l in t.splitlines() if not l.startswith(b"#")]
            check(strip(x) == strip(y), "%s: %s" % (what, f))
        else:
            strip = lambda t: [l for l in t.splitlines() if not l.startswith((b"#", b"track"))]
            check(strip(x) == strip(y), "%s: %s" % (what, f))


RULES = ["", "-q 20", "-bq 20", "-s", "-s -bq 13 -q 10", "-u", "-P", "-J", "-x 0", "-x 8 -incl 1", "-incl 32", "-minlen 100",
         "-minid 0.98", "-minid 0.95 -noid drop -bq 10 -s", "-mapq255 drop -q 1", "-noqual drop -bq 5"]


def depth_all(bam, cram, ref, D, what, tables=("site", "chr.stat", "win.stat")):
    for o in RULES:
        o = o.split()
        r = ["-r", ref] if "-minid" in o and ref else []
        a = cli("depth", "-i", bam, "-S", "-plain", "-w", 1000, "-o", D + "/b", *o)
        b = cli("depth", "-i", cram, "-S", "-plain", "-w", 1000, "-o", D + "/c", *o, *r)
        for t in tables:
            check(numbers("%s/b.%s" % (D, t)) == numbers("%s/c.%s" % (D, t)), "%s depth %s: %s" % (what, " ".join(o), t))
        hints = lambda p: [l for l in p.stderr.splitlines() if not re.search("输出|完成|索引", l)]
        check(hints(a) == hints(b), "%s depth %s: messages %s | %s" % (what, " ".join(o), hints(a), hints(b)))


def samtools_depth(cram, ref, D, what):
    """Every position against samtools depth, which reads CRAM itself."""
    rules = [("", ""), ("-q 20", "-Q 20"), ("-J -P", "-J -G 0x904")]
    if not any(l.split(b"\t", 10)[9] == b"*" for l in sam("view", "-T", ref, "-F", "4", cram).splitlines()):
        rules.append(("-bq 20 -x 0", "-q 20 -g 1796"))  # samtools counts nothing of a read without SEQ, depthtrace keeps it
    for mine, theirs in rules:
        cli("depth", "-i", cram, "-S", "-plain", "-o", D + "/c", *mine.split())
        t = sam("depth", "--reference", ref, *theirs.split(), cram)
        got = [l.split(b"\t")[:3] for l in text(D + "/c.site").splitlines() if not l.startswith(b"#")]
        want = [l.split(b"\t") for l in t.splitlines()]
        want = [x for x in want if x[2] != b"0"]
        check(got == want, "%s depth %s = samtools depth %s (%d, %d positions)" % (what, mine, theirs, len(got), len(want)))


def index_same(cram, D, what):
    c = D + "/ix.cram"
    shutil.copy(cram, c)
    cli("index", c)
    sam("index", c, D + "/st.crai")
    a, b = gzip.open(c + ".crai").read(), gzip.open(D + "/st.crai").read()
    check(a == b, "%s: index differs from that of samtools" % what)


class Viewer:
    def __init__(self, port, *args):
        self.port = port
        self.p = subprocess.Popen([BIN, "gui", "-no-browser", "-p", str(port), "-t", "2", *args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=ENV)
        for _ in range(200):
            m = re.search(r"token=([0-9a-f]+)", self.p.stdout.readline())
            if m:
                self.tok = m.group(1)
                break
        time.sleep(0.3)

    def post(self, path, body=None):
        req = urllib.request.Request("http://127.0.0.1:%d%s" % (self.port, path), headers={"X-Token": self.tok, "Content-Type": "application/json"},
                                     data=None if body is None else json.dumps(body).encode())
        try:
            return json.loads(urllib.request.urlopen(req).read())
        except urllib.error.HTTPError as e:
            return json.loads(e.read())

    def job(self, path, body):
        r = self.post(path, body)
        if "job" not in r:
            return r
        while True:
            j = self.post("/api/job?wait=2000&id=" + r["job"])
            if j["state"] != "running":
                return j.get("result") or j

    def close(self):
        self.p.kill()
        self.p.wait()


def commands(bam, cram, ref, regions, D, what, bed):
    """compare, evidence, scan, cohort, bamdiff, plot and replay on both files."""
    ev = ("record_id", "mate_record")
    R = [x for r in regions for x in ("-R", r)]
    for i, (a, b, extra) in enumerate((("default", "q=30,P,s", []), ("u", "bq=20,x=1024", ["-w", "2000"]), ("s", "minid=0.97,J", ["-evidence"]), ("minid=0.9,s", "P,bq=15,minlen=60", ["-evidence", "-identity", "records"]))):
        A, B = "%s/cmpb%d" % (D, i), "%s/cmpc%d" % (D, i)
        args = [*R, "-A", a, "-B", b, "-T", "10,20", "-tracks", "all", "-gz", "no", *extra]
        cli("compare", "-i", bam, *args, "-o", A)
        cli("compare", "-i", cram, *args, "-r", ref, "-o", B)
        same_dirs(A, B, "%s compare %s : %s" % (what, a, b), drop=ev)
        p = run("replay", "-manifest", B + "/manifest.json", "-o", B + "/replay")
        check(p.returncode == 0, "%s replay of a CRAM manifest: exit %d %s" % (what, p.returncode, p.stderr[-300:]))
        m = json.load(open(B + "/manifest.json"))
        check(m["inputs"][0]["format"].startswith("CRAM ") and m["reference"]["fasta"] == ref and "format" not in json.load(open(A + "/manifest.json"))["inputs"][0],
              what + ": format and reference in the manifest")
    # a manifest made from the BAM file, replayed on the CRAM file
    p = run("replay", "-manifest", D + "/cmpb0/manifest.json", "-i", cram, "-o", D + "/cross")
    check(p.returncode == 3 and "输出结果  相同" in p.stderr and "文件格式不同" in p.stderr, "%s replay on the other format: exit %d %s" % (what, p.returncode, p.stderr[-500:]))
    p = run("replay", "-manifest", D + "/cmpc0/manifest.json", "-i", bam, "-o", D + "/cross2")
    check(p.returncode == 3 and "输出结果  相同" in p.stderr, "%s replay of a CRAM manifest on the BAM file: exit %d %s" % (what, p.returncode, p.stderr[-500:]))
    # evidence, intervals, figure from the manifest
    for k, x in (("b", bam), ("c", cram)):
        cli("evidence", "-manifest", "%s/cmp%s0/manifest.json" % (D, k), "-o", "%s/ev_%s.tsv" % (D, k), *(["-r", ref] if k == "c" else []))
        cli("intervals", "-manifest", "%s/cmp%s0/manifest.json" % (D, k), "-T", "10", "-state", "all", "-o", "%s/iv_%s.bed" % (D, k))
        cli("figure", "-manifest", "%s/cmp%s0/manifest.json" % (D, k), "-R", regions[0], "-o", "%s/fig_%s.svg" % (D, k))
        cli("scan", "-i", x, *R, "-P", "default", "-vary", "q=10,30", "-vary", "bq=20", "-vary", "s", "-vary", "minid=0.98", "-T", "20", "-r", ref, "-o", "%s/scan%s" % (D, k))
        cli("plot", "-i", x, "-R", regions[0], "-o", "%s/plot_%s.svg" % (D, k))
    cut = lambda p: [[v for i, v in enumerate(l.split(b"\t")) if i not in (0, 1)] for l in numbers(p).splitlines()]
    head = [l for l in text(D + "/ev_b.tsv").splitlines() if l.startswith(b"#")][-1][1:].split(b"\t")
    ids = [i for i, c in enumerate(head) if c.decode() in ev]
    rows = lambda p: [[v for i, v in enumerate(l.split(b"\t")) if i not in ids] for l in numbers(p).splitlines()]
    check(rows(D + "/ev_b.tsv") == rows(D + "/ev_c.tsv") and (FILES or len(rows(D + "/ev_b.tsv")) > 0), what + " evidence")
    check(numbers(D + "/iv_b.bed") == numbers(D + "/iv_c.bed"), what + " intervals")
    check(numbers(D + "/fig_b.tsv") == numbers(D + "/fig_c.tsv"), what + " figure")
    check(numbers(D + "/plot_b.depth.txt") == numbers(D + "/plot_c.depth.txt"), what + " plot")
    same_dirs(D + "/scanb", D + "/scanc", what + " scan", drop=("compare_command",))
    # both files as two samples: every target has the same numbers
    open(D + "/s.tsv", "w").write("%s\tbam\t1\n%s\tcram\t2\n" % (bam, cram))
    cli("cohort", "-l", D + "/s.tsv", "-b", bed, "-T", "20", "-o", D + "/cohort")
    for f in os.listdir(D + "/cohort"):
        if f.startswith("matrix"):
            for l in numbers(D + "/cohort/" + f).splitlines():
                c = l.split(b"\t")
                check(c[-1] == c[-2], "%s cohort %s: %s" % (what, f, l[:120]))
    # the two files compared read by read: no difference
    p = cli("bamdiff", "-1", bam, "-2", cram, *R, "-T", "20", "-o", D + "/diff")
    t = [l.split(b"\t") for l in text(D + "/diff/classes.tsv").splitlines()]
    check(all(int(l[t[0].index(b"delta") if b"delta" in t[0] else -1]) == 0 for l in t if not l[0].startswith(b"#")), what + " bamdiff: " + p.stderr[-300:])
    check("差 0（" in p.stderr, what + " bamdiff: " + p.stderr[-300:])


def pairs(d):
    """The CRAM files of a directory, each with a FASTA file that has one of its sequences (by MD5)."""
    md5 = {}
    for f in sorted(os.listdir(d)):
        if f.endswith((".fa", ".fasta")):
            name, h = None, None
            for l in open(d + "/" + f):
                if l[0] == ">":
                    if name:
                        md5.setdefault((name, h.hexdigest()), d + "/" + f)
                    name, h = l[1:].split()[0], hashlib.md5()
                else:
                    h.update(l.strip().upper().encode())
            if name:
                md5.setdefault((name, h.hexdigest()), d + "/" + f)
    for f in sorted(os.listdir(d)):
        if f.endswith(".cram"):
            sq = [dict(x.split(":", 1) for x in l.split("\t")[1:]) for l in sam("view", "-H", d + "/" + f).decode().splitlines() if l.startswith("@SQ")]
            ref = [md5[q["SN"], q.get("M5")] for q in sq if (q["SN"], q.get("M5")) in md5]
            if ref:
                yield [d + "/" + f, ref[0]]
            else:
                print("%-48s no reference here" % f)


def main():
    for x in sys.argv[3:]:
        if "=" not in x:
            FILES.extend(pairs(x))
    T = tempfile.TemporaryDirectory()
    D = T.name
    if FILES:
        for k, (cram, ref) in enumerate(FILES):
            cram, ref = os.path.abspath(cram), os.path.abspath(ref)
            what, d = os.path.basename(cram), "%s/%d" % (D, k)
            os.mkdir(d)
            c, b = d + "/x.cram", d + "/x.bam"
            shutil.copy(cram, c)
            sam("view", "-b", "-T", ref, "-o", b, c)
            sam("index", b)
            index_same(c, d, what)
            if os.path.exists(cram + ".crai"):  # an index somebody else wrote
                shutil.copy(cram + ".crai", c + ".crai")
            depth_all(b, c, ref, d, what)
            samtools_depth(c, ref, d, what)
            n0 = fails
            big = max((l.split("\t") for l in sam("idxstats", b).decode().splitlines() if l[0] != "*"), key=lambda x: int(x[2]))
            pos = [int(l.split(b"\t")[3]) for l in sam("view", "-F", "4", b, big[0]).splitlines()[:200000]]
            mid = pos[len(pos) // 2]
            reg = "%s:%d-%d" % (big[0], max(1, mid - 20000), min(int(big[1]), mid + 20000))
            open(d + "/t.bed", "w").write("".join("%s\t%d\t%d\tt%d\n" % (big[0], max(0, p - 300), min(int(big[1]), p + 300), i) for i, p in enumerate(sorted(set(pos[::max(1, len(pos) // 30)])))))
            commands(b, c, ref, [reg], d, what, d + "/t.bed")
            print("%-48s %9s alignments  %s" % (what, sam("view", "-c", c, "-T", ref).decode().strip(), "ok" if fails == n0 else "FAILED"), flush=True)
        print("%d checks, %d failures" % (checks, fails))
        return
    # ------------------------------------------------------ simulated files
    subprocess.run([sys.executable, HERE + "/cram_gen.py", S, D + "/gen"], check=True, stdout=subprocess.DEVNULL)
    subprocess.run([sys.executable, HERE + "/scenario_gen.py", D + "/scen"], check=True, stdout=subprocess.DEVNULL)
    # a reference for the scenario: the majority of what its reads say, so
    # that most reads equal it, as they do in real data
    sam("consensus", "-a", "--mode", "simple", "-f", "fasta", "-o", D + "/scen.fa", D + "/scen/scenario.bam")
    seq = "".join(l.strip() for l in open(D + "/scen.fa") if l[0] != ">").replace("*", "N")
    name, ln = [(l.split("\t")[1][3:], int(l.split("\t")[2][3:])) for l in sam("view", "-H", D + "/scen/scenario.bam").decode().splitlines() if l.startswith("@SQ")][0]
    seq = (seq + "N" * ln)[:ln]
    open(D + "/scen.fa", "w").write(">%s\n" % name + "".join(seq[i:i + 60] + "\n" for i in range(0, ln, 60)))
    g = D + "/gen/"
    n = 0
    for k in ("v21", "v30", "archive", "slices", "multi", "noref", "embed", "lossy"):
        c = D + "/s_%s.cram" % k
        shutil.copy(g + "small.%s.cram" % k, c)
        b = D + "/s_%s.bam" % k
        sam("view", "-b", "-T", g + "ref.fa", "-o", b, c)
        sam("index", b)
        index_same(c, D, k)
        d = "%s/%s" % (D, k)
        os.mkdir(d)
        depth_all(b, c, g + "ref.fa", d, k)
        samtools_depth(c, g + "ref.fa", d, k)
        open(d + "/t.bed", "w").write("chrA\t100\t900\ta\nchrA\t4000\t4200\tb\nchrB\t0\t4001\tc\nchrC\t1\t2\td\n")
        commands(b, c, g + "ref.fa", ["chrA:1-9,000", "chrB:101-3,900"], d, k, d + "/t.bed")
    for k, o in (("30", "version=3.0"), ("31", "version=3.1,seqs_per_slice=2000"), ("sm", "version=3.1,small,seqs_per_slice=1000,slices_per_container=5")):
        d = "%s/big%s" % (D, k)
        os.mkdir(d)
        c, b = d + "/x.cram", d + "/x.bam"
        sam("view", "-T", D + "/scen.fa", "-O", "cram," + o, "-o", c, D + "/scen/scenario.bam")
        sam("view", "-b", "-T", D + "/scen.fa", "-o", b, c)
        sam("index", b)
        index_same(c, d, "scenario " + k)
        depth_all(b, c, D + "/scen.fa", d, "scenario " + k)
        samtools_depth(c, D + "/scen.fa", d, "scenario " + k)
        open(d + "/t.bed", "w").write("".join("chrS\t%d\t%d\tx%d\n" % (p, p + 700, p) for p in range(500, 119000, 2300)))
        commands(b, c, D + "/scen.fa", ["chrS:20,001-90,000"], d, "scenario " + k, d + "/t.bed")
    # the original BAM (its reads have an NM tag) replayed and compared, too
    p = cli("bamdiff", "-1", D + "/scen/scenario.bam", "-2", D + "/big30/x.cram", "-R", "chrS", "-T", "20", "-o", D + "/odiff")
    check("差 0（" in p.stderr, "bamdiff of the original: " + p.stderr[-300:])

    # ------------------------------------------------- where the reference is
    c, ref = D + "/s_v30.cram", g + "ref.fa"
    need = ["depth", "-i", c, "-minid", "0.9", "-o", D + "/x"]
    p = run(*need)
    check(p.returncode == 1 and "需要参考序列" in p.stderr and "-r" in p.stderr, "no reference: " + p.stderr)
    p = run("compare", "-i", c, "-R", "chrA", "-B", "q=30", "-evidence", "-o", D + "/x_cmp")
    check(p.returncode == 1 and "需要参考序列" in p.stderr, "evidence without the reference: " + p.stderr)
    p = run("compare", "-i", c, "-R", "chrA", "-B", "q=30,s,u,bq=20", "-o", D + "/x_cmp")
    check(p.returncode == 0, "rules that do not need the reference: " + p.stderr)
    want = cli(*need, "-r", ref) and text(D + "/x.chr.stat.gz")
    seqs = {}
    for l in open(ref):
        if l[0] == ">":
            nm = l[1:].strip()
            seqs[nm] = ""
        else:
            seqs[nm] += l.strip().upper()
    os.makedirs(D + "/cache/ab", exist_ok=True)
    for s in seqs.values():
        h = hashlib.md5(s.encode()).hexdigest()
        os.makedirs("%s/md5/%s/%s" % (D, h[:2], h[2:4]), exist_ok=True)
        open("%s/md5/%s/%s/%s" % (D, h[:2], h[2:4], h[4:]), "w").write(s)
        open("%s/cache/%s" % (D, h), "w").write(s)
    for e in ({"REF_CACHE": D + "/md5/%2s/%2s/%s"}, {"REF_PATH": "/nowhere/%s:" + D + "/cache/%s"}, {"REF_PATH": "http://example.org/%s" + os.pathsep + D + "/cache"}):
        p = run(*need, env=dict(ENV, **e))
        check(p.returncode == 0 and text(D + "/x.chr.stat.gz") == want, "reference from %s: %s" % (e, p.stderr))
    os.makedirs(D + "/ur")
    shutil.copy(ref, D + "/ur/ref.fa")
    sam("view", "-T", D + "/ur/ref.fa", "-O", "cram", "-o", D + "/ur/x.cram", D + "/s_v30.bam")
    p = run("depth", "-i", D + "/ur/x.cram", "-minid", "0.9", "-o", D + "/x")
    check(p.returncode == 0 and numbers(D + "/x.chr.stat.gz") == b"".join(l for l in want.splitlines(True) if not l.startswith(b"#")), "reference from the UR field: " + p.stderr)
    # compressed with bgzip: samtools writes such files as BGZF text
    raw, z = open(ref, "rb").read(), b""
    for i in range(0, len(raw), 6000):
        d = zlib.compressobj(6, 8, -15)
        x = d.compress(raw[i:i + 6000]) + d.flush()
        z += struct.pack("<4BI2BH2BHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(x) + 25) + x + struct.pack("<II", zlib.crc32(raw[i:i + 6000]), len(raw[i:i + 6000]))
    open(D + "/ref.fa.gz", "wb").write(z + bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
    p = run(*need, "-r", D + "/ref.fa.gz")
    check(p.returncode == 0 and text(D + "/x.chr.stat.gz") == want, "reference compressed with bgzip: " + p.stderr)
    # wrong ones
    t = open(ref).read()
    i = t.index("\n") + 3001
    while t[i] in "\nN":
        i += 1
    open(D + "/one.fa", "w").write(t[:i] + "N" + t[i + 1:])
    for f in (c, D + "/s_multi.cram"):
        p = run("depth", "-i", f, "-minid", "0.9", "-r", D + "/one.fa", "-o", D + "/x")
        check(p.returncode == 1 and "参考序列与 CRAM 不符" in p.stderr and "MD5" in p.stderr, "one base differs: " + p.stderr)
    open(D + "/names.fa", "w").write(t.replace(">chr", ">other"))
    p = run("depth", "-i", c, "-minid", "0.9", "-r", D + "/names.fa", "-o", D + "/x")
    check(p.returncode == 1 and "没有序列 chrA" in p.stderr, "other names: " + p.stderr)
    s = seqs["chrA"][:-5]
    open(D + "/len.fa", "w").write(">chrA\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n")
    p = run("depth", "-i", c, "-minid", "0.9", "-r", D + "/len.fa", "-o", D + "/x")
    check(p.returncode == 1 and "8995" in p.stderr and "9000" in p.stderr, "other length: " + p.stderr)
    p = run("depth", "-i", c, "-r", D + "/missing.fa", "-o", D + "/x")
    check(p.returncode == 1 and "参考基因组" in p.stderr, "no such FASTA: " + p.stderr)
    # ------------------------------------------------------- damaged input
    b = open(D + "/big30/x.cram", "rb").read()
    for what, x, msg in (("cut", b[:len(b) // 2], "不完整|中断|损坏"), ("one byte", b[:200000] + bytes([b[200000] ^ 4]) + b[200001:], "损坏"), ("no end marker", b[:-38], "结束标记"), ("empty", b[:20], "CRAM"), ("version 4", b[:4] + b"\x04" + b[5:], "不支持")):
        open(D + "/bad.cram", "wb").write(x)
        p = run("depth", "-i", D + "/bad.cram", "-a", "-bq", "1", "-o", D + "/x")
        if os.path.exists(D + "/bad.cram.crai"):
            os.remove(D + "/bad.cram.crai")
        ok = p.returncode == (0 if what == "no end marker" else 1)
        check(ok and re.search(msg, p.stderr), "%s: exit %d %s" % (what, p.returncode, p.stderr[-300:]))
    # an index that does not fit (test_index.py has many more): the results are
    # those of an index that samtools makes afresh
    shutil.copy(D + "/big30/x.cram", D + "/ix2.cram")
    sam("index", D + "/ix2.cram")
    right = text(D + "/ix2.cram.crai").splitlines(True)
    cli("depth", "-i", D + "/ix2.cram", "-w", "200", "-o", D + "/right")
    good = [numbers(D + "/right.%s.stat.gz" % x) for x in ("chr", "win")]
    check(good == [numbers(D + "/x.%s.stat.gz" % x) for x in ("chr", "win")] if cli("depth", "-i", D + "/big30/x.bam", "-w", "200", "-o", D + "/x") else False, "fresh index: same as BAM")
    sam("index", D + "/s_v30.cram", D + "/other.crai")
    k = len(right) // 2
    for what, b in (("of another file", open(D + "/other.crai", "rb").read()), ("without its first line", b"".join(right[1:])), ("without a line in the middle", b"".join(right[:k] + right[k + 1:])),
                    ("without its last line", gzip.compress(b"".join(right[:-1]))), ("empty", b""), ("empty, compressed", gzip.compress(b""))):
        open(D + "/ix2.cram.crai", "wb").write(b)
        p = run("depth", "-i", D + "/ix2.cram", "-w", "200", "-o", D + "/x")
        check(p.returncode == 0 and good == [numbers(D + "/x.%s.stat.gz" % x) for x in ("chr", "win")] and "没有使用索引" in p.stderr, "index %s: exit %d %s" % (what, p.returncode, p.stderr))
        check(open(D + "/ix2.cram.crai", "rb").read() == b, "index %s: was changed" % what)
    # not sorted
    h = sam("view", "-h", D + "/s_v30.bam").decode().splitlines()
    k = next(i for i, l in enumerate(h) if l[0] != "@")
    sam("view", "-T", ref, "-O", "cram", "-o", D + "/uns.cram", "-", input=("\n".join(h[:k] + h[k:][::-1]) + "\n").encode())
    p = run("depth", "-i", D + "/uns.cram", "-o", D + "/x")
    check(p.returncode == 1 and "排序" in p.stderr, "unsorted: " + p.stderr)
    # by name, on one sequence: the slices alone do not show it
    sam("sort", "-n", "-O", "cram", "--reference", D + "/scen.fa", "-o", D + "/byname.cram", D + "/big30/x.bam")
    for o in ("version=3.0", "version=3.0,seqs_per_slice=100000"):
        sam("view", "-T", D + "/scen.fa", "-O", "cram," + o, "-o", D + "/uns.cram", D + "/byname.cram")
        if os.path.exists(D + "/uns.cram.crai"):
            os.remove(D + "/uns.cram.crai")
        for x in (["depth", "-i", D + "/uns.cram", "-o", D + "/x"], ["depth", "-i", D + "/uns.cram", "-R", "chrS:50000-51000", "-o", D + "/x"]):
            p = run(*x)
            check(p.returncode == 1 and "排序" in p.stderr, "sorted by name (%s): exit %d %s" % (o, p.returncode, p.stderr))
    # ------------------------------------------------------------- viewer
    os.rename(D + "/scen.fa", D + "/moved.fa")  # the header (UR) names the old place
    v = Viewer(18995, D + "/big30/x.bam", D + "/big30/x.cram")
    try:
        f = v.post("/api/info")["files"]
        check(len(f) == 2 and f[1]["index"] == "CRAI" and f[1]["refs"][0].get("data"), "viewer: files %s" % f)
        ids = [x["id"] for x in f]
        view = {"mode": "region", "chrom": "chrS", "start": 20000, "end": 60000, "bin": 10, "px": 1200}
        for flt in ({"excl": 1796}, {"excl": 1796, "mapq": 30}, {"excl": 1796, "noOverlap": True}, {"excl": 1796, "unique": True}, {"excl": 1796, "minBaseQ": 20}):
            r = v.job("/api/depth", dict(view, files=ids, filter=flt))
            ok = "tracks" in r and r["tracks"][0]["segs"] == r["tracks"][1]["segs"] and r["tracks"][0]["stats"] == r["tracks"][1]["stats"]
            check(ok, "viewer %s: %s" % (flt, str(r)[:200]))
        r = v.job("/api/depth", dict(view, files=[ids[1]], filter={"excl": 1796, "minIdent": 0.98}))
        check("参考" in json.dumps(r, ensure_ascii=False), "viewer: identity without the reference: " + str(r)[:300])
        r = v.post("/api/ref", {"path": D + "/moved.fa"})
        check(r.get("seqs") == 1, "viewer: reference %s" % r)
        r = v.job("/api/depth", dict(view, files=ids, filter={"excl": 1796, "minIdent": 0.98}))
        check("tracks" in r and r["tracks"][0]["segs"] == r["tracks"][1]["segs"], "viewer: identity with the reference: " + str(r)[:300])
        q = {"mode": "region", "chrom": "chrS", "start": 30000, "end": 30500, "bin": 1, "px": 500, "filter": {"excl": 1796}, "filterB": {"excl": 1796, "mapq": 30}, "thresholds": [20], "limit": 1000}
        e = [v.post("/api/evidence", dict(q, files=[i])) for i in ids]
        key = lambda r: [[x for h, x in zip(r["header"], l) if h not in ("record_id", "mate_record")] for l in r.get("rows") or []]
        check(key(e[0]) == key(e[1]) and len(key(e[0])) > 0, "viewer: evidence " + str(e[1])[:300])
    finally:
        v.close()
    print("%d checks, %d failures" % (checks, fails))


main()
sys.exit(1 if fails else 0)
