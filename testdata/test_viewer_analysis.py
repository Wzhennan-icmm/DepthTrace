#!/usr/bin/env python3
"""The viewer's newer analyses give what the command line gives.

usage: test_viewer_analysis.py BIN SIMDATA_DIR

Sensitivity rule, threshold intervals, comparison figure, rule scan, two
BAMs and the cohort page, each against the files of the command it names.
With playwright and a Chrome (CHROME=/path) the page itself is driven too.
"""
import base64, json, os, re, shlex, shutil, subprocess, sys, tempfile, time, urllib.error, urllib.parse, urllib.request
import xml.dom.minidom

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mincase, scenario_gen  # noqa: E402

BIN, DATA = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
CHROME = os.environ.get("CHROME", "/usr/bin/google-chrome")
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("FAIL " + msg, flush=True)


def cli(*a):
    p = subprocess.run([BIN] + [str(x) for x in a], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return p


def rows(path):
    head, out = None, []
    for l in open(path, encoding="utf-8"):
        l = l.rstrip("\n")
        if l.startswith("track") or l.startswith("# "):
            continue
        if l.startswith("#"):
            head = l[1:].split("\t")
            continue
        out.append(dict(zip(head, l.split("\t"))))
    return out


class Viewer:
    def __init__(self, port, *args):
        self.port = port
        self.p = subprocess.Popen([BIN, "gui", "-no-browser", "-p", str(port), "-t", "2", *args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for _ in range(200):
            m = re.search(r"token=([0-9a-f]+)", self.p.stdout.readline())
            if m:
                self.tok = m.group(1)
                break
        time.sleep(0.3)
        self.files = json.loads(self.get("/api/info"))["files"]

    def get(self, path, body=None):
        req = urllib.request.Request("http://127.0.0.1:%d%s" % (self.port, path), headers={"X-Token": self.tok, "Content-Type": "application/json"},
                                     data=None if body is None else json.dumps(body).encode())
        return urllib.request.urlopen(req).read()

    def post(self, path, body):
        try:
            return json.loads(self.get(path, body))
        except urllib.error.HTTPError as e:
            return json.loads(e.read())

    def job(self, path, body):
        r = self.post(path, body)
        if "job" not in r:
            return r
        while True:
            j = json.loads(self.get("/api/job?wait=2000&id=" + r["job"]))
            if j["state"] != "running":
                return j.get("result", j)

    def q(self, path, body):
        return self.get(path + ("&" if "?" in path else "?") + "q=" + urllib.parse.quote(json.dumps(body)))


def main():
    tmp = tempfile.mkdtemp(prefix="va_")
    os.chdir(tmp)
    scenario_gen.main("scen")
    mincase.make(".")
    open("g.gff3", "w").write("chrS\ts\tgene\t30001\t40000\t.\t+\t.\tID=g1;Name=DUPA\nchrS\ts\tmRNA\t30001\t40000\t.\t+\t.\tID=t1;Parent=g1\nchrS\ts\texon\t31001\t33000\t.\t+\t.\tParent=t1\n")
    v = Viewer(8843, "-g", "g.gff3", "scen/scenario.bam", os.path.join(DATA, "A_bai.bam"), "case.bam", os.path.join(DATA, "A_csi.bam"))
    try:
        ids = [f["id"] for f in v.files]
        D = dict(excl=1796)
        base = dict(files=[ids[0]], file=ids[0], mode="region", chrom="chrS", start=0, end=120000, bin=1, px=1000, filter=D, filterB=dict(excl=1796, mapq=30, primary=True, noOverlap=True), thresholds=[20])
        # the sensitivity rule: the same function as compare -sensitivity
        for flt, a in ((dict(unique=True), "u"), (dict(unique=True, minBaseQ=20), "u,bq=20"), (dict(mapq=5, minIdent=0.9), "q=5,minid=0.9"), (dict(unique=True, mapq=1, minBaseQ=20), "u,q=1,bq=20")):
            r = v.post("/api/sensitivity", dict(filter=dict(D, **flt)))
            cli("compare", "-i", "case.bam", "-R", "c", "-A", a, "-sensitivity", "-o", "s")
            pb = json.load(open("s/manifest.json"))["policies"]["B"]
            check({k: x for k, x in r["policyB"].items() if k != "name"} == {k: x for k, x in pb.items() if k != "name"}, "-A %s: page and command derive the same rule B" % a)
            sq = dict(base, files=[ids[2]], file=ids[2], chrom="c", start=400, end=500, filter=dict(D, **flt), filterB=r["filterB"], thresholds=[1], sens=True)
            c = v.job("/api/compare", sq)["compare"][0]
            check(c["checked"] and not c.get("exceed") and (c["sumA"], c["sumB"]) == (100, 0), "-A %s on the page: 100/0, B <= A checked" % a)
            m = json.loads(v.q("/api/cmpmanifest", sq))
            check("-sensitivity" in m["command"] and m["params"]["sensitivity"]["dropped"] == r["info"]["dropped"] and m["summary"]["sensitivity_check"]["positions_B_gt_A"] == 0, "-A %s: the exported manifest says so" % a)
        r = v.post("/api/sensitivity", dict(filter=D))
        check("没有会产生不可判断" in r.get("error", ""), "no threshold, no sensitivity rule")
        # threshold intervals
        cli("compare", "-i", "scen/scenario.bam", "-R", "chrS", "-A", "default", "-B", "q=30,P,s", "-T", 20, "-o", "cmp")
        cli("intervals", "-manifest", "cmp/manifest.json", "-state", "all", "-g", "g.gff3", "-o", "all.bed")
        want = rows("all.bed")
        r = v.post("/api/flips", dict(base, states="all", limit=5000))
        got = [(x["start"], x["end"], x["state"], x["bases"], x["genes"], x["why"]) for x in r["rows"]]
        check(got == [(int(x["start"]), int(x["end"]), x["state"], int(x["state_bases"]), x["genes"], x["reasons"]) for x in want], "page lists the same %d intervals as the command" % len(want))
        check(r["bases"][1] == 12988, "newly below 20x: 12,988 bp")
        body = v.q("/api/flips?download=1", dict(base, states="all")).decode()
        strip = lambda t: [l for l in t.splitlines() if not l.startswith("track")]
        check(strip(body) == strip(open("all.bed").read()), "the exported BED equals the command's")
        r = v.post("/api/flips", dict(base, states="below", gene="DUPA", feature="exon", minLen=5))
        check(r["rows"] and all(31000 <= x["start"] and x["end"] <= 33000 and x["bases"] >= 5 for x in r["rows"]), "by gene and size")
        check("没有基因 NOPE" in v.post("/api/flips", dict(base, states="below", gene="NOPE")).get("error", ""), "unknown gene: message")
        x = r["rows"][0]
        e = v.post("/api/evidence", dict(base, start=x["start"], end=x["end"]))
        check(e["total"] > 0 and e["reasons"][0]["reasons"] == "mapq", "an interval leads to its reads")
        c = v.job("/api/compare", dict(base, bin=1000))
        d = c["tracks"][2]["segs"][0]
        check(abs(sum(d["below"]) * 1000 - 12988) < 60 and d["low"][61] == 1 and d["below"][61] == 0, "the track carries the states; the deletion is low, not newly below")
        # figure
        svg = v.q("/api/cmpfigure?format=svg", dict(base, theme="dark", lang="en", width=900)).decode()
        xml.dom.minidom.parseString(svg)
        check("Contributions" in svg and "12,988" in svg, "figure as SVG")
        check(v.q("/api/cmpfigure?format=pdf", dict(base)).startswith(b"%PDF"), "figure as PDF")
        cli("figure", "-manifest", "cmp/manifest.json", "-o", "f.svg", "-g", "g.gff3")
        check(v.q("/api/cmpfigure?format=tsv", dict(base, width=1200)).decode() == open("f.tsv").read(), "the numbers of the figure equal the command's")
        # scan
        r = v.job("/api/scan", dict(base, vary=["q=20,30", "s"], rules=["strict:q=30,P,s"], width=1000))
        cmd = shlex.split(r["command"])
        cli(*cmd[1:-1], "scan")
        ch = {x["rule"]: x for x in rows("scan/changes.tsv")}
        check(all((x["below"], x["above"], x["only"]) == tuple(int(ch[x["name"]][k]) for k in ("newly_below", "newly_above", "only_this_rule")) for x in r["rules"] if not x["base"]), "scan: page and command agree")
        s = json.load(open("scan/manifest.json"))["summary"]
        check((r["all"], r["none"], r["depends"]) == (s["all_reach_20"], s["none_reach_20"], s["depends_20"]) and next(x for x in r["rules"] if x["name"] == "strict")["below"] == 12988, "scan totals")
        xml.dom.minidom.parseString(r["svg"])
        check("需要至少一条" in v.job("/api/scan", dict(base, vary=[], rules=[])).get("error", ""), "scan without other rules: message")
        # two files
        b2 = dict(base, files=[ids[1]], file=ids[1], file2=ids[3], chrom="chrA", start=100000, end=140000, search="region")
        r = v.job("/api/bamdiff", b2)
        check(r["classes"] is None and r["sum1"] == r["sum2"] > 0 and r["total"] == 0, "two files with the same reads: no difference")
        check("不同的文件" in v.job("/api/bamdiff", dict(b2, file2=ids[1])).get("error", ""), "one file twice: message")
        check("参考不一致" in v.job("/api/bamdiff", dict(b2, file2=ids[0])).get("error", ""), "other references: refused")
        # cohort page
        open("t.bed", "w").write("chrS\t30000\t31000\tdup\nchrS\t60000\t61000\tdel\nchrA\t100000\t101000\ta\n")
        r = v.job("/api/cohort", dict(files=ids[:2], filter=D, thresholds=[20], F=0.95, bed=os.path.abspath("t.bed"), batches={ids[0]: "x"}))
        page = v.get(r["url"]).decode()
        data = json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>', page, re.S).group(1))
        check(r["samples"] == 2 and r["targets"] == 3 and [t[0] for t in data["targets"]] == ["dup", "del", "a"] and data["samples"][0][1] == "x", "cohort page of the open files")
        try:
            urllib.request.urlopen("http://127.0.0.1:%d%s" % (v.port, r["url"]))
            check(False, "the cohort page needs the token")
        except urllib.error.HTTPError as e:
            check(e.code == 401, "the cohort page needs the token")
        browser(v)
    finally:
        v.p.terminate()
        v.p.wait()
        os.chdir("/")
        shutil.rmtree(tmp)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


def browser(v):
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        print("playwright not installed: page not driven")
        return
    if not os.path.exists(CHROME):
        print("no Chrome: page not driven")
        return
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=CHROME, args=["--no-sandbox"])
        cx = b.new_context(viewport={"width": 1400, "height": 950})
        pg = cx.new_page()
        errs = []
        pg.on("pageerror", lambda e: errs.append(str(e.stack or e)[:400]))
        pg.on("console", lambda m: errs.append(m.text) if m.type == "error" else None)
        pg.goto("http://127.0.0.1:%d/?token=%s" % (v.port, v.tok))
        idle = "window.__bd && __bd.S.view && !__bd.S.loading && __bd.S.data"
        pg.wait_for_function(idle)
        pg.evaluate("()=>{const {S,setView}=__bd; S.files.slice(1).forEach(f=>f.visible=false); S.cmp.T=20; setView({mode:'region',chrom:'chrS',start:0,end:120000});}")
        pg.wait_for_timeout(400)
        pg.wait_for_function(idle)
        pg.click("#cmpBtn")
        pg.fill("#cmpT", "20")
        pg.click("#bPresetQ")
        pg.check("#cmpOn")
        pg.wait_for_function(idle + " && __bd.S.data.compare")
        pg.keyboard.press("Escape")
        pg.evaluate("()=>{document.querySelectorAll('.pop').forEach(p=>p.classList.remove('show')); __bd.showCmpTab(); __bd.renderBottom();}")
        pg.click("#flRun")
        pg.wait_for_function("__bd.S.flips && __bd.S.flips.rows")
        n = pg.locator(".flbox tbody tr").count()
        check(n == pg.evaluate("__bd.S.flips.rows.length") > 3, "the page shows %d threshold intervals" % n)
        k = n // 2
        pg.click(".flbox tbody tr >> nth=%d" % k)
        pg.wait_for_function("__bd.S.evid && !__bd.S.evid.loading")
        s = pg.evaluate("({sel: __bd.S.cmpSel, row: __bd.S.flips.rows[%d], total: __bd.S.evid.total})" % k)
        check(s["sel"]["start"] == s["row"]["start"] and s["sel"]["end"] == s["row"]["end"] and s["total"] > 0, "a click on an interval reads back its reads")
        pg.click(".flbox tbody tr >> nth=%d >> button" % k)
        pg.wait_for_function(idle + " && __bd.S.view.end - __bd.S.view.start < 100000")
        vw = pg.evaluate("__bd.S.view")
        check(vw["start"] <= s["row"]["start"] and vw["end"] >= s["row"]["end"], "zoom to the interval")
        with pg.expect_download() as dl:
            pg.click("#fig_svg")
        check(dl.value.suggested_filename.endswith(".svg"), "the figure downloads")
        pg.click("#cmpBtn")
        pg.evaluate("()=>{__bd.S.filter.unique=true;}")
        pg.click("#bPresetU")
        pg.wait_for_function(idle + " && __bd.S.data.compare && __bd.S.data.compare[0].checked")
        check(pg.evaluate("__bd.S.cmp.filter.mapq255Drop && __bd.S.cmp.filter.unique && !__bd.S.cmp.filter.noIdentDrop"), "the preset takes the effective thresholds (unique implies MAPQ)")
        pg.evaluate("()=>{const {S,requestData}=__bd; document.querySelectorAll('.pop').forEach(p=>p.classList.remove('show')); S.filter.unique=false; S.cmp.on=false; S.ana.vary='q=30; s'; S.ana.T=20; requestData();}")
        pg.wait_for_timeout(300)
        pg.wait_for_function(idle)
        pg.click("#anaBtn")
        pg.click("#anaRun")
        pg.wait_for_function("__bd.S.anaRes && __bd.S.anaRes.svg")
        check(pg.locator("#anaWrap img").count() == 1 and pg.locator("#anaWrap tbody tr").count() == 3, "scan results on the page")
        check(not errs, "no script errors (%s)" % errs[:2])
        b.close()


if __name__ == "__main__":
    main()
