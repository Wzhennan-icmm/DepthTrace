#!/usr/bin/env python3
"""Replay, verify and input identity (review section 3).

usage: test_replay.py BIN SIMDATA_DIR

Checks that the viewer and the command line are held to the same standard:
a manifest exported from the viewer carries the digests of the complete,
lossless outputs, and replay/verify fail when one base's depth changes, two
differences swap places or a reason label changes. Input identity: records
digests survive recompression (file digest does not), evidence keeps a
stable digest without the BGZF offsets, and the replay report tells apart
equal records, equal file bytes and equal outputs.
"""
import gzip, io, json, os, pickle, re, shutil, subprocess, sys, tempfile, time, urllib.parse, urllib.request, zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402
import __main__  # noqa: E402
__main__.Rec = simbam.Rec

BIN, DATA = sys.argv[1], sys.argv[2]
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
    print(("ok   " if ok else "FAIL ") + msg, flush=True)


def run(*args):
    return subprocess.run([BIN] + list(args), capture_output=True, text=True)


def rec(ref, pos, name, n, mapq=60, flag=0):
    r = simbam.Rec(ref, pos, name, flag, mapq, [(n, "M")])
    r.tags = [("NM", "C", 0)]
    return r


def write(path, refs, recs, **kw):
    recs = sorted(recs, key=lambda r: (r.ref, r.pos))
    simbam.write_bam(path, refs, recs, **kw)
    simbam.write_bai(path + ".bai", refs, recs)


def recompress(src, dst, block, level):
    """Same bytes, new BGZF blocks and compression level, new index: what
    `samtools view -b --output-fmt-option level=1` or a re-blocking tool does."""
    raw = gzip.decompress(open(src, "rb").read())
    w = simbam.BgzfWriter(dst, block, level)
    w.write(raw)
    w.close()
    for ext in (".bai", ".csi"):
        if os.path.exists(dst + ext):
            os.remove(dst + ext)
    p = run("index", dst)
    assert p.returncode == 0, p.stderr


def verdicts(stderr):
    return {k: v for k, v in re.findall(r"^  (记录内容|文件字节|输出结果|呈现配置)  (\S+)", stderr, re.M)}


def report(d):
    r = json.load(open(os.path.join(d, "replay_report.json")))
    return r["record_content"], r["file_bytes"], r["outputs"]


def main():
    tmp = tempfile.mkdtemp(prefix="replay_")
    refs, recs = pickle.load(open(os.path.join(DATA, "A.pkl"), "rb"))
    # ------------------------------------------------------------ CLI: identity levels, recompression
    bam = os.path.join(tmp, "a.bam")
    write(bam, refs, recs, block_size=65280, level=6)
    out = os.path.join(tmp, "cli")
    p = run("compare", "-i", bam, "-R", "chrA:100001-160000", "-A", "s,J", "-B", "s,q=20,bq=33", "-o", out, "-evidence", "-identity", "file", "-t", "3")
    check(p.returncode == 0, "compare -identity file")
    m = json.load(open(os.path.join(out, "manifest.json")))
    inp = m["inputs"][0]
    check(inp["identity"] == "file" and len(inp["file_sha256"]) == 64 and inp["records"]["count"] > 0 and len(inp["records"]["sha256"]) == 64,
          "manifest: file SHA-256 and records digest (%d records)" % inp["records"]["count"])
    ev = [o for o in m["outputs"] if o["file"].startswith("evidence")][0]
    check(len(ev["stable_sha256"]) == 64 and ev["stable_sha256"] != ev["content_sha256"], "evidence has a stable digest besides the content digest")
    check(m["presentation"]["gzip"] == "auto" and "gzip" not in m["params"], "compression is presentation, not a parameter")
    p = run("replay", "-manifest", os.path.join(out, "manifest.json"), "-o", os.path.join(tmp, "cli_r"), "-t", "1")
    v = verdicts(p.stderr)
    check(p.returncode == 0 and v == {"记录内容": "相同", "文件字节": "相同", "输出结果": "相同", "呈现配置": "相同"}
          and report(os.path.join(tmp, "cli_r")) == ("same", "same", "same"), "replay: verdicts on records, bytes and outputs, exit 0: %s" % v)
    # records digest does not depend on threads or task layout
    o2 = os.path.join(tmp, "cli_t1")
    run("compare", "-i", bam, "-R", "chrA:100001-160000", "-A", "s,J", "-B", "s,q=20,bq=33", "-o", o2, "-evidence", "-identity", "records", "-t", "1")
    m2 = json.load(open(os.path.join(o2, "manifest.json")))
    check(m2["inputs"][0]["records"] == inp["records"] and "file_sha256" not in m2["inputs"][0], "records digest identical with 1 and 3 threads")
    # over a whole chromosome (many tasks): every record meeting the region once, whatever the task layout
    digs = []
    for th in ("1", "3"):
        od = os.path.join(tmp, "whole_t" + th)
        run("compare", "-i", bam, "-R", "chrA", "-A", "default", "-B", "q=30", "-o", od, "-tracks", "none", "-identity", "records", "-t", th)
        digs.append(json.load(open(os.path.join(od, "manifest.json")))["inputs"][0]["records"])
    n_chra = sum(1 for r in recs if r.ref == 0)
    check(digs[0] == digs[1] and digs[0]["count"] == n_chra,
          "records digest of a whole chromosome: same with 1 and 3 threads, %d records = %d on chrA" % (digs[0]["count"], n_chra))
    # recompressed copy at the same path: file digest changes, records and stable evidence do not
    shutil.copy(bam, bam + ".orig")
    shutil.copy(bam + ".bai", bam + ".bai.orig")
    recompress(bam + ".orig", bam, 20000, 1)
    p = run("replay", "-manifest", os.path.join(out, "manifest.json"), "-o", os.path.join(tmp, "cli_rz"))
    v = verdicts(p.stderr)
    check(p.returncode == 0 and v.get("记录内容") == "相同" and v.get("文件字节") == "不同" and "重新压缩" in p.stderr
          and report(os.path.join(tmp, "cli_rz")) == ("same", "different", "same"), "recompressed BAM: same records, different bytes, same outputs")
    check(v.get("输出结果") == "相同" and "record_id 随 BGZF 偏移改变" in p.stderr, "recompressed BAM: evidence equal up to record_id (stable digest)")
    rz = json.load(open(os.path.join(tmp, "cli_rz", "manifest.json")))
    evz = [o for o in rz["outputs"] if o["file"].startswith("evidence")][0]
    check(evz["content_sha256"] != ev["content_sha256"] and evz["stable_sha256"] == ev["stable_sha256"]
          and rz["inputs"][0]["file_sha256"] != inp["file_sha256"], "content digest of evidence and file SHA-256 differ, stable digest equal")
    key = lambda path: sorted(l.split("\t")[6] for l in open(path) if not l.startswith("#"))
    check(key(os.path.join(out, "evidence.tsv")) == key(os.path.join(tmp, "cli_rz", "evidence.tsv")), "record_key unchanged by recompression")
    # light identity: the recompressed file is reported, not silently accepted
    shutil.copy(bam + ".orig", bam)
    shutil.copy(bam + ".bai.orig", bam + ".bai")
    ol = os.path.join(tmp, "light")
    run("compare", "-i", bam, "-R", "chrA:100001-160000", "-A", "default", "-B", "q=30", "-o", ol)
    recompress(bam + ".orig", bam, 20000, 1)
    p = run("replay", "-manifest", os.path.join(ol, "manifest.json"), "-o", os.path.join(tmp, "light_r"))
    v = verdicts(p.stderr)
    check(p.returncode == 3 and v.get("输出结果") == "相同" and v.get("记录内容") == "未核对" and v.get("文件字节") in ("不同", "未核对"),
          "light identity, recompressed file: numbers equal, identity not verified, exit 3 (%s)" % v)
    # a changed record: identity and numbers both fail
    shutil.copy(bam + ".orig", bam)
    shutil.copy(bam + ".bai.orig", bam + ".bai")
    recs2 = list(recs)
    k = next(i for i, r in enumerate(recs2) if r.ref == 0 and 120_000 < r.pos < 121_000 and r.mapq >= 30 and not r.flag & 0xF04)
    r0 = recs2[k]
    r1 = simbam.Rec(r0.ref, r0.pos + 1, r0.name, r0.flag, r0.mapq, r0.cigar, r0.next_ref, r0.next_pos, r0.tlen)
    r1.tags = r0.tags
    recs2[k] = r1
    write(bam, refs, recs2)
    p = run("replay", "-manifest", os.path.join(out, "manifest.json"), "-o", os.path.join(tmp, "cli_rc"))
    v = verdicts(p.stderr)
    check(p.returncode == 1 and v.get("记录内容") == "不同" and v.get("输出结果") == "不同", "one record moved by 1 bp: identity changed, numbers differ, exit 1")
    shutil.copy(bam + ".orig", bam)
    shutil.copy(bam + ".bai.orig", bam + ".bai")
    # ------------------------------------------------------------ total delta is not enough: [+1, -1] vs [0, 0]
    small = [("chrS", 1000)]
    x = os.path.join(tmp, "x.bam")
    # A = q=30, B = x=3844: a supplementary MAPQ 60 record is A_only (+1), a MAPQ 10 record is B_only (-1)
    write(x, small, [rec(0, 10, "supp", 1, flag=0x800), rec(0, 20, "low", 1, mapq=10)])
    ox = os.path.join(tmp, "x")
    run("compare", "-i", x, "-R", "chrS:1-100", "-A", "q=30", "-B", "x=3844", "-o", ox, "-tracks", "all", "-gz", "no")
    mx = json.load(open(os.path.join(ox, "manifest.json")))
    write(x, small, [rec(0, 10, "supp", 1, flag=0x800), rec(0, 10, "low", 1, mapq=10)])
    p = run("replay", "-manifest", os.path.join(ox, "manifest.json"), "-o", os.path.join(tmp, "x_r"))
    rx = json.load(open(os.path.join(tmp, "x_r", "manifest.json")))
    check(mx["summary"]["delta_sum"] == 0 and rx["summary"]["delta_sum"] == 0 and p.returncode == 1 and "不同  depth_delta.bedGraph" in p.stderr,
          "delta [+1,-1] vs [0,0]: same total (0), replay still fails on the per-base digests")
    # an old viewer manifest (no digests) only gets the weak check, and says so
    old = dict(mx)
    old["outputs"] = []
    old["format"] = "bamdepth-manifest/1"
    json.dump(old, open(os.path.join(tmp, "old.json"), "w"))
    p = run("replay", "-manifest", os.path.join(tmp, "old.json"), "-o", os.path.join(tmp, "old_r"))
    check(p.returncode == 3 and "仅总差" in p.stderr, "old manifest without digests: weak check reported, exit 3")
    # ------------------------------------------------------------ viewer export: same standard as the CLI
    port = 8841
    g = subprocess.Popen([BIN, "gui", "-no-browser", "-p", str(port), "-t", "2", bam], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    try:
        tok = None
        for _ in range(100):
            mm = re.search(r"token=([0-9a-f]+)", g.stdout.readline())
            if mm:
                tok = mm.group(1)
                break
        time.sleep(0.3)

        def get(path):
            req = urllib.request.Request("http://127.0.0.1:%d%s" % (port, path), headers={"X-Token": tok})
            return urllib.request.urlopen(req).read()
        fid = json.loads(get("/api/info"))["files"][0]["id"]
        q = dict(files=[fid], file=fid, mode="region", chrom="chrA", start=120_000, end=126_000, bin=40, px=900,
                 filter=dict(excl=1796, noOverlap=True, countDel=True), filterB=dict(excl=1796, noOverlap=True, mapq=20, minBaseQ=33),
                 thresholds=[3, 10])
        qs = urllib.parse.quote(json.dumps(q))
        gm = json.loads(get("/api/cmpmanifest?q=" + qs))
        check(len(gm["outputs"]) >= 7 and all(len(o["content_sha256"]) == 64 for o in gm["outputs"]),
              "viewer manifest carries the digests of %d lossless outputs" % len(gm["outputs"]))
        check(gm["regions"][0]["region"] == "chrA:120001-126000" and gm["presentation"]["source"] == "viewer" and gm["presentation"]["bin"] == 40
              and gm["inputs"][0]["records"]["count"] > 0 and gm["policies"]["B"]["min_base_quality"] == 33,
              "viewer manifest: the queried interval, records digest, policies; view/bin kept as presentation")
        cmd = gm["command"]
        oc = os.path.join(tmp, "from_cmd")
        p = run(*(cmd[1:cmd.index("-o")] + ["-o", oc]))
        mc = json.load(open(os.path.join(oc, "manifest.json")))
        check([o["content_sha256"] for o in mc["outputs"]] == [o["content_sha256"] for o in gm["outputs"]],
              "the manifest's command line reproduces every viewer digest")
        mp = os.path.join(tmp, "viewer.json")
        open(mp, "w").write(json.dumps(gm))
        p = run("replay", "-manifest", mp, "-o", os.path.join(tmp, "viewer_r"))
        v = verdicts(p.stderr)
        check(p.returncode == 0 and v == {"记录内容": "相同", "文件字节": "未核对", "输出结果": "相同", "呈现配置": "不参与核对"}, "replay of the viewer manifest: %s" % v)
        # result bundle: verify, then tamper
        z = zipfile.ZipFile(io.BytesIO(get("/api/cmpmanifest?bundle=1&q=" + qs)))
        bd = os.path.join(tmp, "bundle")
        z.extractall(bd)
        root = os.path.join(bd, os.listdir(bd)[0])
        p = run("verify", "-manifest", os.path.join(root, "manifest.json"))
        check(p.returncode == 0 and "结果文件与清单一致" in p.stderr, "bundle verifies against its manifest")

        def tampered(fname, edit, what):
            path = os.path.join(root, fname)
            orig = open(path).read()
            open(path, "w").write(edit(orig))
            p = run("verify", "-manifest", os.path.join(root, "manifest.json"))
            check(p.returncode == 1 and ("不同  " + fname) in p.stderr, "tampered bundle fails verification: " + what)
            open(path, "w").write(orig)

        def one_base(t):  # split one run and change the depth of a single base
            lines = t.split("\n")
            i = next(i for i, l in enumerate(lines) if l and not l.startswith("track") and int(l.split("\t")[2]) - int(l.split("\t")[1]) > 2)
            c, s, e, val = lines[i].split("\t")
            s, e = int(s), int(e)
            lines[i:i + 1] = ["%s\t%d\t%d\t%d" % (c, s, s + 1, int(val) + 1), "%s\t%d\t%d\t%s" % (c, s + 1, e, val)]
            return "\n".join(lines)

        def swap(t):  # two differences trade places (same total)
            lines = t.split("\n")
            idx = [i for i, l in enumerate(lines) if l and not l.startswith("track")]
            a, b = next((a, b) for a in idx for b in idx if a < b and lines[a].split("\t")[3] != lines[b].split("\t")[3]
                        and int(lines[a].split("\t")[2]) - int(lines[a].split("\t")[1]) == int(lines[b].split("\t")[2]) - int(lines[b].split("\t")[1]))
            fa, fb = lines[a].split("\t"), lines[b].split("\t")
            fa[3], fb[3] = fb[3], fa[3]
            lines[a], lines[b] = "\t".join(fa), "\t".join(fb)
            return "\n".join(lines)

        def relabel(t):
            for x, y in (("\tmapq\t", "\tmapq255\t"), ("\tmate_transfer\t", "\tmate_overlap\t"), ("\tbase_quality\t", "\tcount_deletions\t")):
                if x in t:
                    return t.replace(x, y, 1)
            raise RuntimeError("no reason label to change")
        tampered("depth_A.bedGraph", one_base, "one base of A changed by 1")
        tampered("depth_delta.bedGraph", swap, "two differences swapped")
        tampered("reasons.tsv", relabel, "a reason label changed")
    finally:
        g.terminate()
        g.wait()
    shutil.rmtree(tmp)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
