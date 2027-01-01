# depthtrace fair performance matrix

depthtrace 2.4.0, 2 CPU cores, 5 repetitions (median), threads 2

## w9 the same work with other tools, CRAM input

| data | work | program | 1 thread: wall s (CPU s, RSS MB) | 2 threads: wall s (CPU s, RSS MB) | result |
|---|---|---|---|---|---|
| BAM | 1-kb windows | depthtrace | 0.70 (0.70, 28) | 0.55 (1.04, 43) |  |
| BAM | 1-kb windows | pandepth | 1.41 (1.40, 125) | 1.03 (1.65, 126) | same numbers |
| BAM | 1-kb windows, mates once | depthtrace | 0.88 (0.87, 27) | 0.61 (1.15, 45) |  |
| BAM | 1-kb windows, mates once | mosdepth | 1.32 (1.32, 81) | 1.28 (1.90, 81) | other definition |
| BAM | every position, text | depthtrace | 1.24 (1.12, 40) | 0.94 (1.39, 50) |  |
| BAM | every position, text | samtools | 1.72 (1.55, 3) | 2.08 (3.03, 4) | same numbers |
| BAM | 500 regions of 300 bp | depthtrace | 0.18 (0.17, 14) | 0.14 (0.25, 18) |  |
| BAM | 500 regions of 300 bp | pandepth | 0.28 (0.27, 120) | 0.33 (0.48, 121) | same numbers |
| BAM | 500 regions of 300 bp | mosdepth | 1.27 (1.26, 80) | 1.13 (1.70, 81) | other definition |
| CRAM 3.0 | 1-kb windows | depthtrace | 0.74 (0.73, 96) | 0.39 (0.73, 117) |  |
| CRAM 3.0 | 1-kb windows | pandepth | 0.88 (0.80, 129) | 0.69 (1.00, 156) | same numbers |
| CRAM 3.0 | 1-kb windows, mates once | depthtrace | 0.87 (0.86, 103) | 0.62 (1.14, 124) |  |
| CRAM 3.0 | 1-kb windows, mates once | mosdepth | 1.22 (1.21, 86) | 1.08 (1.44, 99) | other definition |
| CRAM 3.0 | every position, text | depthtrace | 1.28 (1.15, 93) | 0.86 (1.25, 91) |  |
| CRAM 3.0 | every position, text | samtools | 1.80 (1.63, 8) | 1.42 (1.82, 19) | same numbers |
| CRAM 3.0 | 500 regions of 300 bp | depthtrace | 0.52 (0.51, 57) | 0.31 (0.52, 72) |  |
| CRAM 3.0 | 500 regions of 300 bp | pandepth | 0.55 (0.54, 125) | 0.46 (0.65, 146) | same numbers |
| CRAM 3.0 | 500 regions of 300 bp | mosdepth | 1.17 (1.16, 86) | 1.03 (1.38, 99) | other definition |
| CRAM 3.1 | 1-kb windows | depthtrace | 0.66 (0.66, 90) | 0.38 (0.70, 113) |  |
| CRAM 3.1 | 1-kb windows | pandepth | 0.77 (0.76, 128) | 0.69 (1.01, 155) | same numbers |
| CRAM 3.1 | 1-kb windows, mates once | depthtrace | 1.32 (1.31, 111) | 1.02 (1.96, 137) |  |
| CRAM 3.1 | 1-kb windows, mates once | mosdepth | 1.68 (1.67, 86) | 1.47 (1.83, 97) | other definition |
| CRAM 3.1 | every position, text | depthtrace | 1.06 (0.92, 89) | 0.85 (1.20, 93) |  |
| CRAM 3.1 | every position, text | samtools | 1.30 (1.12, 7) | 1.33 (1.60, 17) | same numbers |
| CRAM 3.1 | 500 regions of 300 bp | depthtrace | 0.34 (0.33, 60) | 0.26 (0.44, 73) |  |
| CRAM 3.1 | 500 regions of 300 bp | pandepth | 0.36 (0.35, 123) | 0.42 (0.53, 145) | same numbers |
| CRAM 3.1 | 500 regions of 300 bp | mosdepth | 1.26 (1.26, 86) | 1.16 (1.46, 97) | other definition |

Medians; the programs take turns. samtools and mosdepth get one extra thread in the column of two threads, PanDepth and depthtrace two.

