#!/usr/bin/env python3
"""Figure scenario for the two-policy comparison (known causes of every difference).

usage: scenario_gen.py OUTDIR

Writes OUTDIR/scenario.bam (+ .bai) and OUTDIR/scenario_truth.json.
One 120-kb reference (chrS), 30x paired-end 2 x 150 bp, fragment length
N(320, 60) clipped to 180-600 bp, so about a third of the pairs overlap.
Three planted features are the only sources of difference between the
default policy and "MAPQ >= 30, primary alignments only, overlapping mates
counted once":

  * a 6-kb segmental duplication: chrS:30,001-36,000 and chrS:80,001-86,000
    are identical; a read lying wholly inside either copy is placed on a
    random copy with MAPQ 0 (a pair wholly inside moves together);
  * a 2-kb deletion in the sample (chrS:60,001-62,000): reads across the
    junction are split into a primary and a supplementary alignment; the
    supplementary piece gets MAPQ 60 when it is at least 50 bp long and
    MAPQ 12 otherwise (pieces under 20 bp stay soft-clipped);
  * overlapping mates (fragments shorter than 300 bp).
"""
import json, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbam  # noqa: E402

L = 120_000
RL = 150
DEPTH = 30
DUP = (30_000, 36_000)
DUP2 = (80_000, 86_000)
DEL = (60_000, 62_000)


def main(outdir):
    rng = random.Random(2026)
    os.makedirs(outdir, exist_ok=True)
    sample_len = L - (DEL[1] - DEL[0])

    def to_ref(s):  # sample coordinate -> reference coordinate
        return s if s < DEL[0] else s + (DEL[1] - DEL[0])

    def in_copy(a, b):  # reference span wholly inside one duplication copy -> offset
        for lo, hi in (DUP, DUP2):
            if lo <= a and b <= hi:
                return a - lo
        return None

    recs = []
    truth = {"pairs": 0, "ambiguous_reads": 0, "split_reads": 0, "supplementary_mapq60": 0,
             "supplementary_mapq12": 0, "overlapping_pairs": 0}
    npairs = DEPTH * sample_len // (2 * RL)
    for i in range(npairs):
        ins = int(min(600, max(180, rng.gauss(320, 60))))
        f = rng.randrange(0, sample_len - ins)
        name = "frag%06d" % i
        reads = []  # (sample start, is_read1, reverse)
        reads.append((f, True, False))
        reads.append((f + ins - RL, False, True))
        truth["pairs"] += 1
        if ins < 2 * RL:
            truth["overlapping_pairs"] += 1
        # alignments of each read: list of (ref pos, cigar, mapq, supplementary)
        alns = []
        for s, r1, rev in reads:
            if s < DEL[0] < s + RL:  # crosses the deletion junction in the sample
                a = DEL[0] - s  # bases left of the junction
                b = RL - a
                truth["split_reads"] += 1
                left = (s, [(a, "M"), (b, "S")])
                right = (DEL[1], [(a, "S"), (b, "M")])
                prim, supp, slen = (left, right, b) if a >= b else (right, left, a)
                al = [(prim[0], prim[1], 60, False)]
                if slen >= 20:
                    q = 60 if slen >= 50 else 12
                    truth["supplementary_mapq60" if q == 60 else "supplementary_mapq12"] += 1
                    hc = [(l, "H" if o == "S" else o) for l, o in supp[1]]
                    al.append((supp[0], hc, q, True))
                alns.append(al)
            else:
                p = to_ref(s)
                alns.append([(p, [(RL, "M")], 60, False)])
        # segmental duplication: reads wholly inside a copy are ambiguous (MAPQ 0)
        offs = [in_copy(al[0][0], al[0][0] + RL) if len(al) == 1 else None for al in alns]
        if offs[0] is not None and offs[1] is not None:
            base = rng.choice((DUP[0], DUP2[0]))
            for k in (0, 1):
                alns[k] = [(base + offs[k], alns[k][0][1], 0, False)]
                truth["ambiguous_reads"] += 1
        else:
            for k in (0, 1):
                if offs[k] is not None:
                    p, cig, _, sup = alns[k][0]
                    alns[k] = [(p, cig, 0, sup)]
                    truth["ambiguous_reads"] += 1
        p1, p2 = alns[0][0][0], alns[1][0][0]
        tlen = (max(p1, p2) + RL) - min(p1, p2)
        for k, (s, r1, rev) in enumerate(reads):
            mate = alns[1 - k][0]
            for j, (pos, cig, mq, sup) in enumerate(alns[k]):
                flag = 1 | 2 | (64 if r1 else 128) | (16 if rev else 32) | (2048 if sup else 0)
                r = simbam.Rec(0, pos, name, flag, mq, cig, next_ref=0, next_pos=mate[0],
                               tlen=(tlen if pos <= mate[0] else -tlen) if not sup else 0)
                tags = [("NM", "C", 0), ("RG", "Z", "grp1")]
                if len(alns[k]) == 2:  # SA tag points at the other piece
                    o = alns[k][1 - j]
                    ocig = "".join("%d%s" % (l, "S" if op == "H" else op) for l, op in o[1])
                    tags.append(("SA", "Z", "chrS,%d,%s,%s,%d,0;" % (o[0] + 1, "-" if rev else "+", ocig, o[2])))
                r.tags = tags
                recs.append(r)
    recs.sort(key=lambda r: (r.pos, r.flag & 2048, r.name))
    refs = [("chrS", L)]
    bam = os.path.join(outdir, "scenario.bam")
    simbam.write_bam(bam, refs, recs, seed=7, rgs=[("grp1", "SCENARIO")])
    simbam.write_bai(bam + ".bai", refs, recs)
    truth.update({"reference": "chrS", "length": L, "duplication_copies": [list(DUP), list(DUP2)],
                  "deletion": list(DEL), "records": len(recs)})
    with open(os.path.join(outdir, "scenario_truth.json"), "w") as fh:
        json.dump(truth, fh, indent=1)
    print(json.dumps(truth))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
