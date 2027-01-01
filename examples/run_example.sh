#!/bin/sh
# DepthTrace worked example (run from anywhere; needs python3 and depthtrace).
#  1. make the simulated scenario: the same alignments on every machine
#     (fixed seed; another zlib may change the compressed bytes)
#  2. replay the shipped manifest: every output digest must match
#  3. from "how many bases" to "where": threshold intervals and their reads
#  4. the static figure
#  5. replay a manifest that version 2.1.0 wrote (the program was called deptrace)
#  6. the samtools depth / mosdepth / PanDepth recipe of rule B
set -e
cd "$(dirname "$0")"
DEPTHTRACE=${DEPTHTRACE:-depthtrace}
PY=python3
command -v python3 >/dev/null 2>&1 || PY=python
"$PY" ../testdata/scenario_gen.py demo
"$DEPTHTRACE" replay -manifest expected/manifest.json -o out
"$DEPTHTRACE" intervals -manifest out/manifest.json -T 20 -state below -g genes.gff3 -G DUPA -f gene -minlen 100 -o out/low.bed -evidence out/low_reads.tsv
"$DEPTHTRACE" figure -manifest out/manifest.json -T 20 -R chrS:22,001-70,000 -g genes.gff3 -o out/figure.svg
"$DEPTHTRACE" replay -manifest ../testdata/legacy/example-2.1.0.json -i demo/scenario.bam -o out_2.1.0
"$DEPTHTRACE" recipe -A "q=30,P,s" -i demo/scenario.bam -R chrS:1-120000
echo
echo "OK: out/figure.svg, out/threshold_20.bed, out/low.bed"
