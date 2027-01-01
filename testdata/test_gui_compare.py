#!/usr/bin/env python3
"""Viewer test of the two-policy comparison (Playwright + Chrome).

usage: test_gui_compare.py BIN SIMDATA_DIR   (CHROME=/path/to/chrome to choose the browser)

Turns comparison on in the viewer, checks the A/B/delta tracks and the
summary, loads evidence by clicking on the plot and for the whole view,
downloads the complete evidence and the replay manifest, then runs the
manifest's command and `depthtrace replay` and compares the numbers.
"""
import asyncio, zipfile, json, os, shutil, subprocess, sys, tempfile, time
from playwright.async_api import async_playwright

if len(sys.argv) < 3:
    sys.exit(__doc__)
BIN = os.path.abspath(sys.argv[1])
D = os.path.join(os.path.abspath(sys.argv[2]), "")
PORT = 8840
TMP = tempfile.mkdtemp(prefix="bd_guicmp_")
CHROME = os.environ.get("CHROME") or shutil.which("google-chrome") or shutil.which("chromium") or None
subprocess.run(["pkill", "-f", "gui -no-browser -p %d" % PORT]); time.sleep(0.3)
LOG = os.path.join(TMP, "gui.log")
log = open(LOG, "w")
open(os.path.join(TMP, "genes.gff3"), "w").write("chrA\ts\tgene\t595001\t600000\t.\t+\t.\tID=g1;Name=G1\nchrA\ts\tmRNA\t595001\t600000\t.\t+\t.\tID=t1;Parent=g1\n"
                                          "chrA\ts\texon\t595001\t596000\t.\t+\t.\tParent=t1\n")
proc = subprocess.Popen([BIN, "gui", "-no-browser", "-p", str(PORT), "-g", os.path.join(TMP, "genes.gff3"), D + "A_bai.bam", D + "B_csi.bam"], stdout=log, stderr=subprocess.STDOUT)
url = None
for _ in range(80):
    time.sleep(0.1)
    t = open(LOG).read()
    if "http://" in t:
        url = [w for w in t.split() if w.startswith("http://")][0]; break
NCHECK = 0


async def main():
    fails = 0

    def check(ok, msg):
        nonlocal fails
        global NCHECK
        NCHECK += 1
        print(("ok   " if ok else "FAIL ") + msg, flush=True)
        fails += 0 if ok else 1
    async with async_playwright() as p:
        b = await p.chromium.launch(executable_path=CHROME, args=["--no-sandbox"])
        ctx = await b.new_context(viewport={"width": 1440, "height": 950}, device_scale_factor=1, accept_downloads=True)
        pg = await ctx.new_page(); errs = []
        pg.on("pageerror", lambda e: errs.append(str(e)))
        pg.on("console", lambda m: errs.append(m.text) if m.type == "error" else None)
        await pg.goto(url); await pg.evaluate("localStorage.clear()"); await pg.goto(url)
        wait = "window.__bd && !__bd.S.loading && /计算|缓存/.test(document.querySelector('#stTime').textContent)"
        await pg.wait_for_function(wait, timeout=30000)
        await pg.fill("#locus", "chrA:590,001-610,000"); await pg.press("#locus", "Enter")
        await pg.wait_for_timeout(300); await pg.wait_for_function(wait, timeout=30000)
        # enable compare: B = A + MAPQ>=30
        await pg.click("#cmpBtn"); await pg.wait_for_timeout(200)
        check(await pg.is_visible("#cmpPop"), "compare popover opens")
        await pg.click("#bPresetQ"); await pg.wait_for_timeout(100)
        await pg.check("#cmpOn"); await pg.wait_for_timeout(500)
        await pg.wait_for_function("window.__bd && !__bd.S.loading && __bd.S.data && __bd.S.data.compare", timeout=30000)
        d = await pg.evaluate("({kinds: __bd.S.data.tracks.map(t => t.kind), names: __bd.S.data.tracks.map(t => t.name), cmp: __bd.S.data.compare.map(c => [c.sumA, c.sumB, c.aOnly, c.bOnly, c.lost])})")
        check(d["kinds"] == ["A", "B", "delta", "A", "B", "delta"], "two samples x (A, B, delta) tracks: %s" % d["kinds"])
        check(all(a - b == ao - bo for a, b, ao, bo, _ in d["cmp"]), "delta = A_only - B_only for each sample: %s" % d["cmp"])
        check(await pg.inner_text("#cmpBtn") == "对比中 ▾", "toolbar shows compare is on")
        await pg.keyboard.press("Escape"); await pg.mouse.click(5, 5); await pg.wait_for_timeout(200)
        await pg.screenshot(path=os.path.join(TMP, "gui_cmp_1.png"))
        # click on the plot: evidence of the unit
        box = await pg.locator("#overlay").bounding_box()
        await pg.mouse.click(box["x"] + box["width"] * 0.45, box["y"] + 120); await pg.wait_for_timeout(300)
        await pg.wait_for_function("__bd.S.evid && !__bd.S.evid.loading", timeout=20000)
        ev = await pg.evaluate("({total: __bd.S.evid.total, shown: __bd.S.evid.shown, err: __bd.S.evid.error, reasons: __bd.S.evid.reasons, sel: __bd.S.cmpSel})")
        check(ev["err"] is None and ev["total"] >= ev["shown"] and ev["sel"] is not None, "click loads evidence of the unit: %s" % {k: ev[k] for k in ("total", "shown", "sel")})
        check(await pg.is_visible("#pCmp") , "compare pane shown")
        rows = await pg.locator("#cmpWrap table.ev tbody tr").count()
        check(rows == ev["shown"], "evidence rows shown (%d)" % rows)
        sm = await pg.evaluate("({a: __bd.S.evid.sumA, b: __bd.S.evid.sumB, ao: __bd.S.evid.aOnly, bo: __bd.S.evid.bOnly, c: __bd.S.evid.cnt, "
                               "pl: __bd.S.evid.plus, mi: __bd.S.evid.minus, locus: __bd.S.evid.locus})")
        summ = await pg.inner_text("#cmpWrap .evsum")
        check(sm["a"] - sm["b"] == sm["ao"] - sm["bo"] + sm["c"] == sm["pl"] - sm["mi"] and sm["locus"] in summ and "IGV" in summ,
              "selection summary: A - B = A_only - B_only + counting = plus - minus, IGV locus shown: %s" % sm)
        hdr = await pg.locator("#cmpWrap table.ev thead th").all_inner_texts()
        check(all(x in hdr for x in ("比对", "位置 (IGV)", "只在 A", "只在 B", "记录键（内容）")), "evidence columns: %s" % hdr)
        await pg.screenshot(path=os.path.join(TMP, "gui_cmp_2.png"))
        # view-wide evidence and downloads
        await pg.click("#evView"); await pg.wait_for_function("__bd.S.evid && !__bd.S.evid.loading", timeout=20000)
        ev2 = await pg.evaluate("({total: __bd.S.evid.total, shown: __bd.S.evid.shown})")
        tot_bases = sum(x["bases"] for x in (await pg.evaluate("__bd.S.evid.reasons")) if x["kind"] == "A_only")
        check(ev2["total"] >= ev["total"] and tot_bases == d["cmp"][0][2], "view evidence: %d records; A_only bases %d = summary %d" % (ev2["total"], tot_bases, d["cmp"][0][2]))
        async with pg.expect_download() as dl:
            await pg.click("#evDl")
        f = await dl.value; await f.save_as(os.path.join(TMP, "ev.tsv"))
        lines = [l for l in open(os.path.join(TMP, "ev.tsv")) if not l.startswith("#")]
        check(len(lines) == ev2["total"], "downloaded evidence is complete (%d rows)" % len(lines))
        async with pg.expect_download() as dl:
            await pg.click("#cmpMan")
        f = await dl.value; await f.save_as(os.path.join(TMP, "man.json"))
        m = json.load(open(os.path.join(TMP, "man.json")))
        check(m["policies"]["B"]["min_mapq"] == 30 and m["summary"]["A_only_bases"] == d["cmp"][0][2] and m["command"][1] == "compare",
              "manifest: policies, summary and command")
        # the manifest's command reproduces the numbers
        cmd = m["command"][:]; cmd[0] = BIN; cmd[-1] = os.path.join(TMP, "review_gui")
        r = subprocess.run(cmd, capture_output=True, text=True)
        rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(TMP, "review_gui", "intervals.tsv"))]
        hdr = [h.lstrip("#") for h in rows[0]]; row = dict(zip(hdr, rows[1]))
        check(r.returncode == 0 and int(row["A_only_bases"]) == m["summary"]["A_only_bases"] and int(row["delta_sum"]) == m["summary"]["delta_sum"],
              "CLI compare from the manifest command gives the same numbers")
        # replay of the viewer's manifest: every lossless output digest, the same standard as the CLI
        rp = subprocess.run([BIN, "replay", "-manifest", os.path.join(TMP, "man.json"), "-o", os.path.join(TMP, "replay")],
                            capture_output=True, text=True)
        check(rp.returncode == 0 and len(m["outputs"]) >= 7 and "输出结果  相同" in rp.stderr and "记录内容  相同" in rp.stderr and "呈现配置  不参与核对" in rp.stderr,
              "replay of the viewer manifest: %d digests, exit %d (%s)" % (len(m["outputs"]), rp.returncode, rp.stderr.strip().splitlines()[-1:]))
        # result bundle (zip) verifies
        async with pg.expect_download() as dl:
            await pg.click("#cmpZip")
        f = await dl.value; await f.save_as(os.path.join(TMP, "bundle.zip"))
        zipfile.ZipFile(os.path.join(TMP, "bundle.zip")).extractall(os.path.join(TMP, "bundle"))
        root = os.path.join(TMP, "bundle", os.listdir(os.path.join(TMP, "bundle"))[0])
        vr = subprocess.run([BIN, "verify", "-manifest", os.path.join(root, "manifest.json")], capture_output=True, text=True)
        check(vr.returncode == 0, "result bundle from the viewer verifies (%s)" % vr.stderr.strip().splitlines()[-1:])
        # switch compare off: back to plain tracks
        await pg.click("#cmpBtn"); await pg.uncheck("#cmpOn"); await pg.wait_for_timeout(400)
        await pg.wait_for_function("window.__bd && !__bd.S.loading && __bd.S.data && !__bd.S.data.compare", timeout=30000)
        check(await pg.evaluate("__bd.S.data.tracks.length") == 2, "compare off: one track per sample")
        check(not errs, "no page errors: %s" % errs[:3])
        await b.close()
    proc.terminate()
    print("TOTAL %d checks, %d failures" % (NCHECK, fails))
    if not fails:
        shutil.rmtree(TMP, ignore_errors=True)
    sys.exit(1 if fails else 0)


asyncio.run(main())
