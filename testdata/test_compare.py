#!/usr/bin/env python3
"""Validate `depthtrace compare` / `evidence` / `replay` against the oracle.

usage: test_compare.py BIN DATA

For several pairs of policies (nested, reversed, non-nested, counting-rule
differences, identical) and regions (single, several, overlapping BED,
windows) it checks every per-base track (A, B, delta, A only, B only,
counting), every interval statistic and threshold flip, the exclusive
reason combinations (records and read-bases), the evidence records (by
BGZF virtual offset), sign reversal when A and B are swapped, equality with
`depth` for identical policies, thread independence and replay.
"""
import hashlib, json, os, pickle, random, shutil, struct, subprocess, sys, tempfile, zlib
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402
import __main__  # noqa: E402
__main__.Rec = simbam.Rec

BIN, DATA = sys.argv[1], sys.argv[2]
QUICK = "--quick" in sys.argv  # fewer policy pairs (mutation testing)
fails = checks = 0


def check(ok, msg):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("FAIL:", msg, flush=True)


def run(args, **kw):
    p = subprocess.run([BIN] + args, capture_output=True, text=True, **kw)
    return p


POLICIES = {
    "default": ("default", dict()),
    "q30P": ("q=30,P", dict(mapq=30, primary=True)),
    "q30": ("q=30", dict(mapq=30)),
    "nosupp": ("x=3844", dict(excl=3844)),
    "J": ("J", dict(count_del=True)),
    "s": ("s", dict(no_overlap=True)),
    "sJq20": ("s,J,q=20", dict(no_overlap=True, count_del=True, mapq=20)),
    "uid": ("u,minid=0.95", dict(unique=True, minid=0.95)),
    "Pid255": ("P,minid=0.9,noid=drop,q=5,mapq255=drop", dict(primary=True, minid=0.9, noid_drop=True, mapq=5, mapq255_drop=True)),
    "len": ("minlen=120,x=0", dict(minlen=120, excl=0)),
    "short": ("minlen=200000", dict(minlen=200000)),
    "bq35": ("bq=35", dict(bq=35)),
    "sq30": ("s,q=30", dict(no_overlap=True, mapq=30)),
    "sJ": ("s,J", dict(no_overlap=True, count_del=True)),
    "sbq33": ("s,bq=33", dict(no_overlap=True, bq=33)),
    "sJbq34": ("s,J,bq=34", dict(no_overlap=True, count_del=True, bq=34)),
    "sf": ("s=first", dict(no_overlap="first")),
    "sfbq33": ("s=first,bq=33", dict(no_overlap="first", bq=33)),
    "x0bq": ("x=0,bq=32", dict(excl=0, bq=32)),
    "x0bqdrop": ("x=0,bq=32,noqual=drop", dict(excl=0, bq=32, noqual_drop=True)),
    "x0bqseq": ("x=0,bq=32,noqual=noseq", dict(excl=0, bq=32, noseq_drop=True)),
}
PAIRS = [("default", "q30P"), ("q30P", "default"), ("nosupp", "q30"), ("default", "J"), ("s", "default"),
         ("sJq20", "s"), ("uid", "Pid255"), ("len", "default"), ("q30", "q30"), ("default", "short"),
         ("bq35", "default"), ("s", "sq30"), ("sJ", "sbq33"), ("sJbq34", "default"), ("x0bq", "x0bqdrop"),
         ("s", "sf"), ("sf", "default"), ("sbq33", "sfbq33"), ("sfbq33", "sJ"), ("x0bqseq", "x0bq")]
QUICK_PAIRS = (("default", "q30P"), ("nosupp", "q30"), ("s", "default"), ("sJq20", "s"), ("q30", "q30"), ("default", "short"),
               ("s", "sq30"), ("sJ", "sbq33"), ("x0bq", "x0bqdrop"), ("s", "sf"), ("sfbq33", "sJ"), ("x0bqseq", "x0bq"))
CAUSE_BITS = {c: 1 << k for k, c in enumerate(simbam.Oracle.CAUSES)}


def read_bedgraph(path, refs):
    tracks = {}
    with open(path) as f:
        for line in f:
            if line.startswith("track"):
                continue
            c, s, e, v = line.split("\t")
            tracks.setdefault(c, []).append((int(s), int(e), int(v)))
    return tracks


def expand(runs, start, end):
    a = np.full(end - start, -10**9, dtype=np.int64)
    for s, e, v in runs:
        if e <= start or s >= end:
            continue
        a[max(s, start) - start:min(e, end) - start] = v
    return a


def nearest_rank(vals, p):
    v = np.sort(vals)
    k = max(int(np.ceil(p * len(v))), 1)
    return int(v[k - 1])


def merged(regs, gap=64 << 10):
    out = []
    for t, s, e in sorted(regs):
        if out and out[-1][0] == t and s <= out[-1][2] + gap:
            out[-1] = (t, out[-1][1], max(out[-1][2], e))
        else:
            out.append((t, s, e))
    return out


def spans_of(mask, off):
    """Runs of True in a boolean array as (start, end) spans."""
    if not mask.any():
        return []
    d = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    return [(int(x) + off, int(y) + off) for x, y in zip(np.nonzero(d == 1)[0], np.nonzero(d == -1)[0])]


def fmt_spans(sp):
    return ";".join("%d-%d" % x for x in sp) or "-"


class RecDiff:
    """One record inside one compared region [s, e): its contributions c_A
    and c_B (blocks minus subtracted overlap; empty when not eligible), the
    positions counted under A only (plus) or B only (minus), and the cause
    of each such position for records eligible under both (independent of
    the Go implementation: plain boolean arrays)."""

    def __init__(self, r, a, b, A, B, s, e):
        self.s, self.e = s, e
        L = e - s

        def mask(sp):
            m = np.zeros(L, dtype=bool)
            for x, y in sp:
                x, y = max(x, s), min(y, e)
                if x < y:
                    m[x - s:y - s] = True
            return m
        z = np.zeros(L, dtype=bool)
        bA, oA = (mask(a[0]), mask(a[1])) if a else (z, z)
        bB, oB = (mask(b[0]), mask(b[1])) if b else (z, z)
        self.cA, self.cB = bA & ~oA, bB & ~oB
        self.plus, self.minus = self.cA & ~self.cB, self.cB & ~self.cA
        self.cause = np.zeros(L, dtype=np.int64)
        if a and b:
            own = bA != bB
            isD = mask(simbam.del_spans(r))
            ovc = CAUSE_BITS["mate_overlap"] if A.get("no_overlap") != B.get("no_overlap") else CAUSE_BITS["mate_transfer"]
            self.cause[own & isD] = CAUSE_BITS["count_deletions"]
            self.cause[own & ~isD] = CAUSE_BITS["base_quality"]
            self.cause[~own] = ovc
            self.cause[~(self.plus | self.minus)] = 0

    def part(self, x, y):
        """Sums inside [x, y): nA, nB, plus, minus, per-cause (plus, minus)."""
        i, j = max(x, self.s) - self.s, min(y, self.e) - self.s
        if i >= j:
            return 0, 0, 0, 0, {}
        pl, mi, ca = self.plus[i:j], self.minus[i:j], self.cause[i:j]
        byc = {}
        for c, bit in CAUSE_BITS.items():
            sel = ca == bit
            p_, m_ = int((pl & sel).sum()), int((mi & sel).sum())
            if p_ or m_:
                byc[c] = (p_, m_)
        return int(self.cA[i:j].sum()), int(self.cB[i:j].sum()), int(pl.sum()), int(mi.sum()), byc


def read_bgzf_at(path, voff, need):
    coff, uoff = voff >> 16, voff & 0xFFFF
    out = b""
    with open(path, "rb") as f:
        f.seek(coff)
        while len(out) < uoff + need:
            hdr = f.read(18)
            if len(hdr) < 18:
                break
            bsize = struct.unpack("<H", hdr[16:18])[0] + 1
            out += zlib.decompress(hdr + f.read(bsize - 18), 31)
    return out[uoff:]


def record_key_at(path, voff, names):
    """record_key recomputed from the BAM bytes: SHA-256 of the 11 SAM fields."""
    bs = struct.unpack("<i", read_bgzf_at(path, voff, 4)[:4])[0]
    rec = read_bgzf_at(path, voff, 4 + bs)[4:4 + bs]
    rid, pos, ln, mq, _, nc, flag, ls, nid, npos, tlen = struct.unpack("<iiBBHHHiiii", rec[:32])
    name = rec[32:32 + ln - 1].decode()
    off = 32 + ln
    cig = list(struct.unpack("<%dI" % nc, rec[off:off + 4 * nc]))
    off += 4 * nc
    seqb, qual = rec[off:off + (ls + 1) // 2], rec[off + (ls + 1) // 2:off + (ls + 1) // 2 + ls]
    aux = rec[off + (ls + 1) // 2 + ls:]
    if nc == 2 and cig[0] & 15 == 4 and cig[0] >> 4 == ls and cig[1] & 15 == 3:  # CG tag
        k = 0
        while k < len(aux):
            tag, t = aux[k:k + 2], chr(aux[k + 2])
            k += 3
            if t in "AcC":
                k += 1
            elif t in "sS":
                k += 2
            elif t in "iIf":
                k += 4
            elif t in "ZH":
                k = aux.index(b"\0", k) + 1
            elif t == "B":
                sub, n = chr(aux[k]), struct.unpack("<I", aux[k + 1:k + 5])[0]
                sz = {"c": 1, "C": 1, "s": 2, "S": 2, "i": 4, "I": 4, "f": 4}[sub]
                if tag == b"CG":
                    cig = list(struct.unpack("<%dI" % n, aux[k + 5:k + 5 + 4 * n]))
                k += 5 + sz * n
    cs = "".join("%d%s" % (c >> 4, "MIDNSHP=X"[c & 15]) for c in cig) or "*"
    rnext = "*" if nid < 0 else ("=" if nid == rid else names[nid])
    seq = "".join("=ACMGRSVTWYHKDBN"[(seqb[i // 2] >> (4 if i % 2 == 0 else 0)) & 15] for i in range(ls)) or "*"
    q = "*" if ls == 0 or qual[0] == 0xFF else "".join(chr(c + 33) for c in qual)
    f = [name, str(flag), names[rid] if rid >= 0 else "*", str(pos + 1), str(mq), cs, rnext, str(npos + 1), str(tlen), seq, q]
    return hashlib.sha256("\t".join(f).encode()).hexdigest()[:16]


def main():
    refs, recs = pickle.load(open(os.path.join(DATA, "A.pkl"), "rb"))
    names = [n for n, _ in refs]
    orc = simbam.Oracle(refs, recs)
    # the pickled records carry the virtual offsets of the last file written
    bam = os.path.join(DATA, "A_noidx.bam")
    tmp = tempfile.mkdtemp(prefix="cmp_test_")
    rnd = random.Random(17)
    # region sets: (args, intervals[(tid, s, e, name)], window)
    bedp = os.path.join(tmp, "ov.bed")
    bed_iv = [(0, 599_000, 601_500, "pile"), (0, 600_200, 603_000, "pile_overlap"), (0, 150_000, 150_001, "one_base"),
              (4, 0, 50_000, "colon_ref"), (1, 120_000, 180_000, "spliced")]
    with open(bedp, "w") as f:
        for t, s, e, n in bed_iv:
            f.write("%s\t%d\t%d\t%s\n" % (names[t], s, e, n))
    sets = [
        (["-R", "chrA:100,001-160,000"], [(0, 100_000, 160_000, "chrA:100,001-160,000")], 0),
        (["-b", bedp], bed_iv, 0),
        (["-R", "chrB:200,001-260,000", "-w", "6997"], [(1, 200_000, 260_000, "chrB:200,001-260,000")], 6997),
        # two regions 70 kb apart (separate tasks) inside 107-kb reads: each read is owned once
        (["-b", os.path.join(tmp, "split.bed")], [(0, 230_000, 230_100, "split1"), (0, 300_000, 300_100, "split2")], 0),
        # 7-bp windows: nearest-rank quantiles with fractional ranks (p*n not an integer)
        (["-R", "chrA:150,001-150,703", "-w", "7"], [(0, 150_000, 150_703, "chrA:150,001-150,703")], 7),
    ]
    with open(os.path.join(tmp, "split.bed"), "w") as f:
        f.write("chrA\t230000\t230100\tsplit1\nchrA\t300000\t300100\tsplit2\n")
    thr = [3, 10]
    for si, (rargs, ivs, win) in enumerate(sets):
        for pa, pb in PAIRS:
            if si == 2 and (pa, pb) not in PAIRS[:4]:
                continue
            if si == 3 and (pa, pb) != ("default", "short"):
                continue
            if si == 4 and (pa, pb) not in PAIRS[:2]:
                continue
            if si != 3 and (pa, pb) == ("default", "short"):
                continue
            if QUICK and (pa, pb) not in QUICK_PAIRS:
                continue
            out = os.path.join(tmp, "c%d_%s_%s" % (si, pa, pb))
            p = run(["compare", "-i", bam] + rargs + ["-A", POLICIES[pa][0], "-B", POLICIES[pb][0], "-o", out, "-T", "3,10",
                                                     "-tracks", "all", "-gz", "no", "-evidence", "-t", "3"])
            check(p.returncode == 0, "compare %s %s %s: %s" % (rargs, pa, pb, p.stderr[-500:]))
            if p.returncode:
                continue
            A, B = POLICIES[pa][1], POLICIES[pb][1]
            tr = {k: read_bedgraph(os.path.join(out, "depth_%s.bedGraph" % k), refs)
                  for k in ("A", "B", "delta", "A_only", "B_only")}
            cnt_path = os.path.join(out, "depth_counting.bedGraph")
            need_cnt = (A.get("count_del", False) != B.get("count_del", False) or A.get("bq", 0) != B.get("bq", 0)
                        or A.get("no_overlap") or B.get("no_overlap"))
            check(os.path.exists(cnt_path) == bool(need_cnt), "counting track present iff needed (%s %s)" % (pa, pb))
            if os.path.exists(cnt_path):
                tr["counting"] = read_bedgraph(cnt_path, refs)
            ivl = [(t, s, e) for t, s, e, _ in ivs]
            exact = merged(ivl, 0)
            # tracks only inside the compared regions
            outside = 0
            for k, tk in tr.items():
                for c, runs in tk.items():
                    t = names.index(c)
                    for x, y, _ in runs:
                        if not any(t == t2 and s2 <= x and y <= e2 for t2, s2, e2 in exact):
                            outside += 1
            check(outside == 0, "tracks stay inside the compared regions (%s %s): %d runs outside" % (pa, pb, outside))
            # per compared region: per-base depths and per-record differences
            D, diffs = {}, {}
            for t, s, e in exact:
                ca = orc.contributions(t, s, e, A)
                cb = orc.contributions(t, s, e, B)
                L = e - s
                arr = {k: np.zeros(L + 1, dtype=np.int64) for k in ("A", "B", "A_only", "B_only", "counting")}

                def addsp(a, sp, v):
                    for x, y in sp:
                        x, y = max(x, s), min(y, e)
                        if x < y:
                            a[x - s] += v
                            a[y - s] -= v
                for i, (bl, ov, _) in ca.items():
                    addsp(arr["A"], bl, 1)
                    addsp(arr["A"], ov, -1)
                for i, (bl, ov, _) in cb.items():
                    addsp(arr["B"], bl, 1)
                    addsp(arr["B"], ov, -1)
                for i in set(ca) | set(cb):
                    a_, b_ = ca.get(i), cb.get(i)
                    rd = RecDiff(orc.by_ref[t][i], a_, b_, A, B, s, e)
                    if not (rd.plus.any() or rd.minus.any()):
                        continue
                    if a_ and not b_:
                        k = "A_only"
                    elif b_ and not a_:
                        k = "B_only"
                    else:
                        k = "counting"
                    diffs.setdefault((t, i), []).append((k, rd, a_, b_))
                    sgn = {"A_only": rd.cA.astype(np.int64), "B_only": rd.cB.astype(np.int64),
                           "counting": rd.cA.astype(np.int64) - rd.cB.astype(np.int64)}[k]
                    arr[k][:-1] += np.diff(np.concatenate([[0], sgn]))
                    arr[k][L] -= sgn[-1]
                d = {k: np.cumsum(v[:-1]) for k, v in arr.items()}
                check(np.array_equal(d["A"], orc.depth(t, s, e, **A)), "oracle self-check A %s %d-%d" % (pa, s, e))
                check(np.array_equal(d["A"] - d["B"], d["A_only"] - d["B_only"] + d["counting"]),
                      "oracle: delta = A_only - B_only + counting")
                for k in ("A", "B", "A_only", "B_only"):
                    got = expand(tr[k].get(names[t], []), s, e)
                    check(np.array_equal(got, d[k]), "track %s %s/%s %s:%d-%d" % (k, pa, pb, names[t], s, e))
                got = expand(tr["delta"].get(names[t], []), s, e)
                check(np.array_equal(got, d["A"] - d["B"]), "delta track %s/%s %s:%d-%d" % (pa, pb, names[t], s, e))
                if "counting" in tr:
                    got = expand(tr["counting"].get(names[t], []), s, e)
                    check(np.array_equal(got, d["counting"]), "counting track %s/%s" % (pa, pb))
                else:
                    check(not d["counting"].any(), "no counting part when the counting rules agree")
                D[(t, s, e)] = {k: (s, v) for k, v in d.items()}
            # intervals
            rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(out, "intervals.tsv")) if not l.startswith("#")]
            hdr = open(os.path.join(out, "intervals.tsv")).readline().lstrip("#").rstrip("\n").split("\t")
            exp_iv = []
            for t, s, e, n in ivs:
                if win:
                    x = s
                    while x < e:
                        y = min((x // win + 1) * win, e)
                        exp_iv.append((t, x, y, n))
                        x = y
                else:
                    exp_iv.append((t, s, e, n))
            check(len(rows) == len(exp_iv), "interval count %d vs %d" % (len(rows), len(exp_iv)))
            reasons = {}
            for l in open(os.path.join(out, "reasons.tsv")):
                if l.startswith("#"):
                    continue
                iid, kind, rs, nrec, nb, npl, nmi = l.rstrip("\n").split("\t")
                reasons[(int(iid), kind, rs)] = (int(nrec), int(nb), int(npl), int(nmi))
            for row, (t, s, e, n) in zip(rows, exp_iv):
                r = dict(zip(hdr, row))
                key = next(k for k in D if k[0] == t and k[1] <= s and e <= k[2])
                DD = D[key]

                def seg(k):
                    off, a = DD[k]
                    return a[s - off:e - off]
                a, b = seg("A"), seg("B")
                L = e - s
                # reason keys and per-cause totals from the per-record differences
                exp, cause_net = {}, {c: 0 for c in CAUSE_BITS}

                def bump(k2, nb_, pl_, mi_):
                    v = exp.setdefault(k2, [0, 0, 0, 0])
                    v[0] += 1
                    v[1] += nb_
                    v[2] += pl_
                    v[3] += mi_
                for (t2, i), lst in diffs.items():
                    if t2 != t:
                        continue
                    for k, rd, a_, b_ in lst:
                        if not (rd.s <= s and e <= rd.e):
                            continue
                        nA, nB, pl, mi, byc = rd.part(s, e)
                        if pl == 0 and mi == 0:
                            continue
                        if k == "A_only":
                            m = orc.evaluate(t, i, B)[0]
                            bump(("A_only", "+".join(orc.REASONS[x] for x in range(len(orc.REASONS)) if m >> x & 1) or "-"), pl, pl, 0)
                            for x in range(len(orc.REASONS)):
                                if m >> x & 1:
                                    bump(("A_only_any", orc.REASONS[x]), pl, pl, 0)
                        elif k == "B_only":
                            m = orc.evaluate(t, i, A)[0]
                            bump(("B_only", "+".join(orc.REASONS[x] for x in range(len(orc.REASONS)) if m >> x & 1) or "-"), mi, 0, mi)
                            for x in range(len(orc.REASONS)):
                                if m >> x & 1:
                                    bump(("B_only_any", orc.REASONS[x]), mi, 0, mi)
                        else:
                            bump(("counting", "+".join(c for c in orc.CAUSES if c in byc)), pl - mi, pl, mi)
                            for c, (p_, m_) in byc.items():
                                bump(("counting_any", c), p_ - m_, p_, m_)
                                cause_net[c] += p_ - m_
                ok = (int(r["start"]) == s and int(r["end"]) == e and int(r["A_sum"]) == a.sum() and int(r["B_sum"]) == b.sum()
                      and int(r["delta_sum"]) == a.sum() - b.sum() and int(r["A_only_bases"]) == seg("A_only").sum()
                      and int(r["B_only_bases"]) == seg("B_only").sum() and int(r["counting_bases"]) == seg("counting").sum()
                      and int(r["counting_deletion_bases"]) == cause_net["count_deletions"]
                      and int(r["counting_quality_bases"]) == cause_net["base_quality"]
                      and int(r["counting_overlap_bases"]) == cause_net["mate_overlap"]
                      and int(r["counting_transfer_bases"]) == cause_net["mate_transfer"]
                      and int(r["A_max"]) == a.max() and int(r["B_max"]) == b.max()
                      and r["A_cov1(%)"] == "%.2f" % (100 * (a > 0).sum() / L) and r["B_cov1(%)"] == "%.2f" % (100 * (b > 0).sum() / L)
                      and r["A_mean"] == "%.3f" % (a.sum() / L))
                for q, col in ((0.5, "median"), (0.1, "p10"), (0.9, "p90")):
                    ok = ok and int(r["A_" + col]) == nearest_rank(a, q) and int(r["B_" + col]) == nearest_rank(b, q)
                for T in thr:
                    ok = ok and int(r["lost_%d" % T]) == ((a >= T) & (b < T)).sum() and int(r["gained_%d" % T]) == ((b >= T) & (a < T)).sum()
                check(ok, "interval %s %s/%s %s:%d-%d %s" % (r["id"], pa, pb, names[t], s, e, row[:20]))
                got = {(k, rs): v for (iid, k, rs), v in reasons.items() if iid == int(r["id"])}
                check(got == {k: tuple(v) for k, v in exp.items()}, "reasons %s %s/%s %s:%d-%d\n  got %s\n  exp %s" % (
                    r["id"], pa, pb, names[t], s, e, sorted(got.items())[:8], sorted(exp.items())[:8]))
            # evidence: every record whose contribution differs inside the regions, once, with its parts
            ev = [l.rstrip("\n").split("\t") for l in open(os.path.join(out, "evidence.tsv")) if not l.startswith("#")]
            eh = [l for l in open(os.path.join(out, "evidence.tsv")) if l.startswith("#interval_ids")][0].lstrip("#").rstrip("\n").split("\t")
            evd = {x[eh.index("record_id")]: dict(zip(eh, x)) for x in ev}
            check(len(evd) == len(ev), "evidence rows unique %s/%s" % (pa, pb))
            exp_ev = {}
            for (t, i), lst in diffs.items():
                r_ = orc.by_ref[t][i]
                e_ = exp_ev.setdefault("v:%x" % r_.voff, dict(nA=0, nB=0, pl=0, mi=0, causes=set(), segA=[], segB=[], k=None, t=t, i=i, mate=None))
                for k, rd, a_, b_ in lst:
                    nA, nB, pl, mi, byc = rd.part(rd.s, rd.e)
                    e_["nA"] += nA
                    e_["nB"] += nB
                    e_["pl"] += pl
                    e_["mi"] += mi
                    e_["causes"] |= set(byc)
                    e_["segA"] += spans_of(rd.cA, rd.s)
                    e_["segB"] += spans_of(rd.cB, rd.s)
                    e_["k"] = k
                    for side in (a_, b_):
                        if side and side[2] is not None:
                            e_["mate"] = "v:%x" % orc.by_ref[t][side[2]].voff
            check(sorted(evd) == sorted(exp_ev), "evidence ids %s/%s: %d rows vs %d expected" % (pa, pb, len(evd), len(exp_ev)))
            bad = []
            for vid, e_ in exp_ev.items():
                g = evd.get(vid)
                if g is None:
                    continue
                if e_["k"] == "A_only":
                    m = orc.evaluate(e_["t"], e_["i"], B)[0]
                    rs_ = "+".join(orc.REASONS[x] for x in range(len(orc.REASONS)) if m >> x & 1) or "-"
                elif e_["k"] == "B_only":
                    m = orc.evaluate(e_["t"], e_["i"], A)[0]
                    rs_ = "+".join(orc.REASONS[x] for x in range(len(orc.REASONS)) if m >> x & 1) or "-"
                else:
                    rs_ = "+".join(c for c in orc.CAUSES if c in e_["causes"])
                want = (e_["k"], rs_, str(e_["nA"]), str(e_["nB"]), str(e_["nA"] - e_["nB"]), str(e_["pl"]), str(e_["mi"]),
                        fmt_spans(e_["segA"]), fmt_spans(e_["segB"]), e_["mate"] or "-")
                have = tuple(g[c] for c in ("class", "reasons", "bases_A", "bases_B", "delta", "plus", "minus", "segments_A", "segments_B", "mate_record"))
                if want != have:
                    bad.append((vid, want, have))
            check(not bad, "evidence columns %s/%s: %d bad %s" % (pa, pb, len(bad), bad[:2]))
            sample = sorted(evd)[:: max(1, len(evd) // 25)]
            kb = [v for v in sample if evd[v]["record_key"] != record_key_at(bam, int(v[2:], 16), names)]
            check(not kb, "record_key = SHA-256 of the SAM fields (%d of %d sampled rows differ)" % (len(kb), len(sample)))
            if (pa, pb) == ("default", "q30P") and si == 0:
                # swapped policies: every track and interval changes sign / swaps parts
                out2 = out + "_swap"
                p = run(["compare", "-i", bam] + rargs + ["-A", POLICIES[pb][0], "-B", POLICIES[pa][0], "-o", out2, "-T", "3,10",
                                                         "-tracks", "all", "-gz", "no", "-t", "2"])
                d1 = read_bedgraph(os.path.join(out, "depth_delta.bedGraph"), refs)
                d2 = read_bedgraph(os.path.join(out2, "depth_delta.bedGraph"), refs)
                check(all([(s, e, -v) for s, e, v in d1[c]] == d2[c] for c in d1), "swapped A/B: delta changes sign")
                a1 = read_bedgraph(os.path.join(out, "depth_A_only.bedGraph"), refs)
                b2 = read_bedgraph(os.path.join(out2, "depth_B_only.bedGraph"), refs)
                check(a1 == b2, "swapped A/B: A_only becomes B_only")
                # thread independence and replay
                out3 = out + "_t1"
                p = run(["compare", "-i", bam] + rargs + ["-A", POLICIES[pa][0], "-B", POLICIES[pb][0], "-o", out3, "-T", "3,10",
                                                         "-tracks", "all", "-gz", "no", "-evidence", "-t", "1"])
                m1 = json.load(open(os.path.join(out, "manifest.json")))
                m3 = json.load(open(os.path.join(out3, "manifest.json")))
                check([o["content_sha256"] for o in m1["outputs"]] == [o["content_sha256"] for o in m3["outputs"]],
                      "outputs identical with 1 and 3 threads")
                p = run(["replay", "-manifest", os.path.join(out, "manifest.json"), "-o", out + "_replay", "-t", "2"])
                check(p.returncode == 0 and "完全一致" in p.stderr, "replay reproduces every output: " + p.stderr[-400:])
                # evidence command for a sub-region equals the rows of compare -evidence in it
                p = run(["evidence", "-manifest", os.path.join(out, "manifest.json"), "-R", "chrA:120,001-121,000"])
                rows_e = [l.split("\t") for l in p.stdout.splitlines() if not l.startswith("#")]
                check(p.returncode == 0 and len(rows_e) > 0, "evidence command runs")
                def pos_set(col):
                    return set() if col == "-" else {q for z in col.split(";") for q in range(*map(int, z.split("-")))}
                sub = [x for x in evd.values() if any(120_000 <= q < 121_000 for q in pos_set(x["segments_A"]) ^ pos_set(x["segments_B"]))]
                check(sorted(x[5] for x in rows_e) == sorted(x["record_id"] for x in sub), "evidence -R matches compare rows: %d vs %d" % (len(rows_e), len(sub)))
            if pa == pb:
                for k in ("delta", "A_only", "B_only"):
                    vals = [v for c in tr[k].values() for _, _, v in c]
                    check(all(v == 0 for v in vals), "identical policies: %s is zero" % k)
                check(len(ev) == 0, "identical policies: no evidence")
                # equals a single `depth` run
                t, s, e, n = ivs[0] if si != 1 else (0, 599_000, 601_500, "")
                p = run(["depth", "-i", bam, "-R", "%s:%d-%d" % (names[t], s + 1, e), "-a", "-stdout", "-q", "30"])
                dep = np.array([int(l.split("\t")[2]) for l in p.stdout.splitlines() if not l.startswith("#")])
                check(np.array_equal(dep, expand(tr["A"][names[t]], s, e)), "identical policies: A equals depth -a")
    shutil.rmtree(tmp)
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
