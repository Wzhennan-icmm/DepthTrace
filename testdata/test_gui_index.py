#!/usr/bin/env python3
"""What the viewer shows for files with a wrong index or without one
(Playwright + Chrome).

usage: test_gui_index.py BIN   (CHROME=/path/to/chrome to choose the browser)

An index file that does not fit is replaced in memory without a click, with a
message, and stays as it is. A file without an index gets a button in the
middle of the page; so does one that was cut short, with the reason.
"""
import json, os, re, shutil, struct, subprocess, sys, tempfile, time, urllib.request
from playwright.sync_api import sync_playwright

if len(sys.argv) < 2:
    sys.exit(__doc__)
BIN = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
CHROME = os.environ.get("CHROME") or shutil.which("google-chrome") or shutil.which("chromium") or None
PORT = 8842
D = tempfile.mkdtemp(prefix="bd_guiidx_")
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    fails += not ok
    print(("ok   " if ok else "FAIL ") + msg, flush=True)


def shifted(b):
    """A BAI whose reads begin one bin further on."""
    b = bytearray(b)
    o = 8
    for _ in range(struct.unpack_from("<i", b, 4)[0]):
        n, = struct.unpack_from("<i", b, o)
        o += 4
        for _ in range(n):
            num, c = struct.unpack_from("<Ii", b, o)
            if 4681 <= num < 37449:
                struct.pack_into("<I", b, o, num + 1)
            o += 8 + 16 * c
        o += 4 + 8 * struct.unpack_from("<i", b, o)[0]
    return bytes(b)


class Viewer:
    def __init__(self, *files):
        self.p = subprocess.Popen([BIN, "gui", "-no-browser", "-p", str(PORT), *files], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for _ in range(200):
            m = re.search(r"http://127\.0\.0\.1:\d+/\?token=\w+", self.p.stdout.readline())
            if m:
                break
        self.url = m.group(0)

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.p.kill()
        self.p.wait()


for name in ("wrong", "none", "short"):
    shutil.copy(HERE + "/cram/small.bam", "%s/%s.bam" % (D, name))
subprocess.run([BIN, "index", D + "/wrong.bam", D + "/short.bam"], check=True, capture_output=True)
right = open(D + "/wrong.bam.bai", "rb").read()
wrong = shifted(right)
open(D + "/wrong.bam.bai", "wb").write(wrong)
whole = open(D + "/short.bam", "rb").read()
open(D + "/short.bam", "wb").write(whole[:len(whole) * 2 // 3])
rows = subprocess.run([BIN, "depth", "-i", D + "/none.bam", "-stdout"], check=True, capture_output=True, text=True).stdout.splitlines()
os.remove(D + "/none.bam.bai")
want = {r.split("\t")[0]: int(r.split("\t")[3]) for r in rows if r and r[0] != "#"}

loaded = "window.__bd && __bd.S.data && !__bd.S.loading && document.querySelector('#empty').style.display === 'none'"
total = "() => __bd.S.data.tracks[0].stats.total"
toasts = "() => [...document.querySelectorAll('#toast .toast')].map(x => x.textContent).join(' | ')"
middle = "() => { const e = document.querySelector('#empty'); return e.style.display === 'none' ? '' : e.innerText; }"
with sync_playwright() as pw:
    b = pw.chromium.launch(executable_path=CHROME, args=["--no-sandbox"])

    def page(v):
        pg = b.new_context(viewport={"width": 1280, "height": 760}).new_page()
        pg.on("pageerror", lambda e: check(False, "error in the page: %s" % e))
        pg.goto(v.url)
        pg.wait_for_function("window.__bd && __bd.S.files.length")
        return pg

    with Viewer(D + "/wrong.bam") as v:
        pg = page(v)
        pg.wait_for_function(loaded, timeout=15000)
        chrom = pg.evaluate("() => __bd.S.view.chrom")
        check(pg.evaluate(total) == want[chrom], "wrong index: depth of %s without a click: %s, %s" % (chrom, pg.evaluate(total), want[chrom]))
        check("与数据不符" in pg.evaluate(toasts) and "只在内存中" in pg.evaluate(toasts), "wrong index: message: " + pg.evaluate(toasts))
        check(pg.locator(".chip .badge.warn").count() == 1 and "没有使用索引" in (pg.locator(".chip .badge.warn").get_attribute("title") or ""), "wrong index: mark on the name of the file")
        check(open(D + "/wrong.bam.bai", "rb").read() == wrong and sorted(os.listdir(D)) == ["none.bam", "short.bam", "short.bam.bai", "wrong.bam", "wrong.bam.bai"], "wrong index: no file was changed")

    with Viewer(D + "/none.bam") as v:
        pg = page(v)
        pg.wait_for_selector("#empty button")
        t = pg.evaluate(middle)
        check("需要先建立索引" in t and "数据文件旁边" in t, "no index: text: " + t.replace("\n", " "))
        box = pg.locator(".chip .badge.link").bounding_box()
        check(box["height"] < 24 and box["width"] > 40, "no index: the button beside the name has one line: %s" % box)
        pg.click("#empty button")
        pg.wait_for_function(loaded, timeout=15000)
        check(pg.evaluate(total) == want[pg.evaluate("() => __bd.S.view.chrom")], "no index: depth after a click")
        check(open(D + "/none.bam.bai", "rb").read() == right, "no index: the index was written")
        pg.click(".chip .x")
        pg.wait_for_function("document.querySelector('#empty').style.display === 'flex'")
        check("还没有打开文件" in pg.evaluate(middle), "all files closed: the first page again")
        pg.click("#emptyAdd")
        pg.wait_for_timeout(500)
        check(pg.locator("text=short.bam").count() > 0 or pg.locator("dialog[open], .modal, #fb").count() > 0, "its button works")

    with Viewer(D + "/short.bam") as v:
        pg = page(v)
        pg.wait_for_selector("#empty button")
        t = pg.evaluate(middle)
        check("没有可用的索引" in t and "不完整" in t, "file cut short: text: " + t.replace("\n", " "))
        pg.click("#empty button")
        pg.wait_for_function("document.querySelector('#toast .err')", timeout=15000)
        check("建立索引失败" in pg.evaluate(toasts), "file cut short: " + pg.evaluate(toasts))
        check("没有可用的索引" in pg.evaluate(middle), "file cut short: the page after that")
    b.close()
print("%d checks, %d failures" % (checks, fails))
if fails:
    print(D)
else:
    shutil.rmtree(D)
sys.exit(fails > 0)
