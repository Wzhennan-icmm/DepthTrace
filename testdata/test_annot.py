#!/usr/bin/env python3
"""Simulate a gene annotation (GFF3, GTF, BED12) and check `depthtrace depth -g`
(gene.stat, PanDepth format) against the depth oracle in simbam.py."""
import os
import pickle
import random
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402
import __main__  # noqa: E402
__main__.Rec = simbam.Rec

BIN, DATA = sys.argv[1], sys.argv[2]


def union(v):
    v = sorted(v)
    out = []
    for s, e in v:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def simulate_genes(refs, seed=11):
    rng = random.Random(seed)
    genes = []
    plan = [(0, 45), (1, 12), (4, 3), (3, 1)]
    k = 0
    for tid, n in plan:
        name, L = refs[tid]
        for _ in range(n):
            k += 1
            span = rng.randint(min(3000, L // 2), min(60000, L - 100))
            gs = rng.randint(0, L - span - 1)
            strand = rng.choice("+-")
            txs = []
            nex = rng.randint(1, 9)
            cuts = sorted(rng.sample(range(gs + 1, gs + span - 1), 2 * nex - 1))
            bounds = [gs] + cuts + [gs + span]
            exons = [(bounds[2 * i], bounds[2 * i + 1]) for i in range(nex)]
            for t in range(rng.randint(1, 3)):
                ex = exons if t == 0 else [e for e in exons if rng.random() < 0.7] or exons[:1]
                coding = rng.random() < 0.8 and k % 13 != 0
                cds = []
                if coding:
                    lo = ex[0][0] + rng.randint(0, max(0, (ex[0][1] - ex[0][0]) // 2))
                    hi = ex[-1][1] - rng.randint(0, max(0, (ex[-1][1] - ex[-1][0]) // 2))
                    cds = [(max(s, lo), min(e, hi)) for s, e in ex if max(s, lo) < min(e, hi)]
                txs.append(dict(id="G%03d.t%d" % (k, t + 1), exons=ex, cds=cds))
            gname = rng.choice(["ABC", "TP", "Zfp", "ctg"]) + str(k)
            if k == 7:
                gname = "ODD;NAME=7"  # URL-escaped in GFF3
            genes.append(dict(id="G%03d" % k, name=gname, chrom=name, strand=strand, start=gs, end=gs + span, txs=txs))
    # a gene on a reference missing from the BAM
    genes.append(dict(id="GZZZ", name="MISSING1", chrom="chrZ", strand="+", start=100, end=900,
                      txs=[dict(id="GZZZ.t1", exons=[(100, 900)], cds=[(200, 800)])]))
    return genes


def esc(s):
    return s.replace("%", "%25").replace(";", "%3B").replace("=", "%3D").replace(",", "%2C")


def write_gff3(path, genes):
    with open(path, "w") as f:
        f.write("##gff-version 3\n")
        for g in genes:
            f.write("%s\tsim\tgene\t%d\t%d\t.\t%s\t.\tID=%s;Name=%s;biotype=protein_coding\n" % (
                g["chrom"], g["start"] + 1, g["end"], g["strand"], g["id"], esc(g["name"])))
            shared = {}
            for t in g["txs"]:
                if g["id"] == "G005":  # CDS attached directly to the gene (no mRNA level)
                    for s, e in t["cds"]:
                        f.write("%s\tsim\tCDS\t%d\t%d\t.\t%s\t0\tParent=%s\n" % (g["chrom"], s + 1, e, g["strand"], g["id"]))
                    break
                f.write("%s\tsim\tmRNA\t%d\t%d\t.\t%s\t.\tID=%s;Parent=%s\n" % (
                    g["chrom"], t["exons"][0][0] + 1, t["exons"][-1][1], g["strand"], t["id"], g["id"]))
                for s, e in t["exons"]:
                    shared.setdefault((s, e), []).append(t["id"])
                for s, e in t["cds"]:
                    f.write("%s\tsim\tCDS\t%d\t%d\t.\t%s\t0\tParent=%s\n" % (g["chrom"], s + 1, e, g["strand"], t["id"]))
                if t["cds"] and t["cds"][0][0] > t["exons"][0][0]:
                    f.write("%s\tsim\tfive_prime_UTR\t%d\t%d\t.\t%s\t.\tParent=%s\n" % (
                        g["chrom"], t["exons"][0][0] + 1, t["cds"][0][0], g["strand"], t["id"]))
            for (s, e), parents in shared.items():  # exons shared by transcripts: Parent=a,b
                f.write("%s\tsim\texon\t%d\t%d\t.\t%s\t.\tParent=%s\n" % (g["chrom"], s + 1, e, g["strand"], ",".join(parents)))


def write_gtf(path, genes):
    with open(path, "w") as f:
        for g in genes:
            a = 'gene_id "%s"; gene_name "%s"; gene_type "protein_coding";' % (g["id"], g["name"])
            f.write("%s\tsim\tgene\t%d\t%d\t.\t%s\t.\t%s\n" % (g["chrom"], g["start"] + 1, g["end"], g["strand"], a))
            for t in g["txs"]:
                ta = a + ' transcript_id "%s";' % t["id"]
                for s, e in t["exons"]:
                    f.write("%s\tsim\texon\t%d\t%d\t.\t%s\t.\t%s\n" % (g["chrom"], s + 1, e, g["strand"], ta))
                for s, e in t["cds"]:
                    f.write("%s\tsim\tCDS\t%d\t%d\t.\t%s\t0\t%s\n" % (g["chrom"], s + 1, e, g["strand"], ta))


def write_bed12(path, genes):
    with open(path, "w") as f:
        f.write("track name=sim\n")
        for g in genes:
            for t in g["txs"]:
                ex = t["exons"]
                s0, e0 = ex[0][0], ex[-1][1]
                ts, te = (t["cds"][0][0], t["cds"][-1][1]) if t["cds"] else (s0, s0)
                f.write("%s\t%d\t%d\t%s\t0\t%s\t%d\t%d\t0\t%d\t%s\t%s\n" % (
                    g["chrom"], s0, e0, t["id"], g["strand"], ts, te, len(ex),
                    ",".join(str(e - s) for s, e in ex) + ",", ",".join(str(s - s0) for s, e in ex) + ","))


def expected_rows(genes, feature, gene_level, fmt):
    rows = []
    for g in genes:
        if fmt == "bed":  # each BED line is its own gene
            units = [(t["id"], [t]) for t in g["txs"]]
        elif gene_level:
            units = [(g["id"], g["txs"])]
        elif fmt == "gff3" and g["id"] == "G005":
            units = [(g["id"], g["txs"][:1])]
        else:
            units = [(t["id"], [t]) for t in g["txs"]]
        for uid, txs in units:
            if feature == "CDS":
                iv = union([x for t in txs for x in t["cds"]])
            else:
                iv = union([x for t in txs for x in t["exons"]])
            if fmt == "gff3" and g["id"] == "G005" and feature == "exon":
                iv = union([x for t in txs[:1] for x in t["cds"]])  # only CDS lines were written
            if iv:
                rows.append((uid, g["chrom"], iv))
    return rows


def main():
    refs, recs = pickle.load(open(os.path.join(DATA, "A.pkl"), "rb"))
    orc = simbam.Oracle(refs, recs)
    tid_of = {n: i for i, (n, _) in enumerate(refs)}
    genes = simulate_genes(refs)
    paths = {"gff3": os.path.join(DATA, "genes.gff3"), "gtf": os.path.join(DATA, "genes.gtf"), "bed": os.path.join(DATA, "genes.bed")}
    write_gff3(paths["gff3"], genes)
    write_gtf(paths["gtf"], genes)
    write_bed12(paths["bed"], genes)
    bam = os.path.join(DATA, "A_bai.bam")
    checks = fails = 0
    for fmt in ("gff3", "gtf", "bed"):
        for feature in ("CDS", "exon"):
            for gene_level in (False, True):
                for fa, fo in (([], {}), (["-s", "-q", "10"], dict(no_overlap=True, mapq=10)),
                               (["-u", "-P", "-minid", "0.9"], dict(unique=True, primary=True, minid=0.9))):
                    args = [BIN, "depth", "-i", bam, "-g", paths[fmt], "-f", feature, "--stdout", "-t", "3"] + fa
                    if gene_level:
                        args.append("-gene")
                    p = subprocess.run(args, capture_output=True, text=True)
                    if p.returncode != 0:
                        print("FAIL run", args, p.stderr)
                        fails += 1
                        continue
                    lines = [l.split("\t") for l in p.stdout.splitlines() if l and not l.startswith("#")]
                    got = {c[3]: c for c in lines}
                    exp = {}
                    for uid, chrom, iv in expected_rows(genes, feature, gene_level, fmt):
                        if chrom not in tid_of:
                            continue
                        d = np.concatenate([orc.depth(tid_of[chrom], s, e, **fo) for s, e in iv])
                        L = sum(e - s for s, e in iv)
                        cov, tot = int(np.count_nonzero(d)), int(d.sum())
                        exp[uid] = [chrom, str(iv[0][0] + 1), str(iv[-1][1]), uid, str(L), str(cov), str(tot),
                                    "%.2f" % (100 * cov / L), "%.2f" % (tot / L)]
                    checks += 1
                    ok = got == exp
                    order_ok = all((tid_of[a[0]], int(a[1])) <= (tid_of[b[0]], int(b[1])) for a, b in zip(lines, lines[1:]))
                    if not ok or not order_ok:
                        fails += 1
                        missing = set(exp) - set(got)
                        extra = set(got) - set(exp)
                        diff = [k for k in exp if k in got and got[k] != exp[k]][:2]
                        print("FAIL", fmt, feature, "gene" if gene_level else "tx", fa, "missing", sorted(missing)[:5],
                              "extra", sorted(extra)[:5], "diff", [(got[k], exp[k]) for k in diff], "order", order_ok)
                    else:
                        print("ok  %-5s %-4s %-4s %-12s %d rows" % (fmt, feature, "gene" if gene_level else "tx", " ".join(fa), len(got)))
    # combined single pass: windows + BED + genes written to files
    pre = os.path.join(DATA, "comb")
    p = subprocess.run([BIN, "depth", "-i", bam, "-o", pre, "-w", "50000", "-b", os.path.join(DATA, "t.bed"), "-g", paths["gtf"], "-plain"],
                       capture_output=True, text=True)
    checks += 1
    ok = p.returncode == 0 and all(os.path.exists(pre + x) for x in (".win.stat", ".bed.stat", ".gene.stat", ".chr.stat"))
    if ok:
        solo = subprocess.run([BIN, "depth", "-i", bam, "-g", paths["gtf"], "--stdout"], capture_output=True, text=True).stdout
        ok = open(pre + ".gene.stat").read() == solo
    if not ok:
        fails += 1
        print("FAIL combined run", p.stderr)
    else:
        print("ok  combined -w -b -g in one pass: gene.stat identical to the -g only run")
    print("TOTAL %d checks, %d failures" % (checks, fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
