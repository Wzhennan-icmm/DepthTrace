#!/bin/sh
# depthtrace worked example (run from anywhere; needs Python 3, NumPy and depthtrace).
#  1. regenerate the simulated scenario: the same bytes on every machine
#     (fixed seed; a different zlib may change the compressed bytes, never
#     the records)
#  2. replay the shipped manifest: every output digest must match
#  3. print the samtools depth / mosdepth / PanDepth recipe of policy B
set -e
cd "$(dirname "$0")"
DEPTHTRACE=${DEPTHTRACE:-${DEPTRACE:-depthtrace}}
python3 ../testdata/scenario_gen.py demo
"$DEPTHTRACE" replay -manifest expected/manifest.json -o out
"$DEPTHTRACE" recipe -A "q=30,P,s" -i demo/scenario.bam -R chrS:1-120000
