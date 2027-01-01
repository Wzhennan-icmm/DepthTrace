# depthtrace fair performance matrix

depthtrace 2.5.0, 2 CPU cores (Intel Xeon, Sapphire Rapids, 2.3 GHz), 5 repetitions (median). Files in the page cache. samtools development version 327f095 after 1.25, mosdepth 0.3.15, PanDepth 2.26, all with libdeflate.

## w8 the same work with other tools

| data | work | program | 1 thread: wall s (CPU s, RSS MB) | 2 threads: wall s (CPU s, RSS MB) | result |
|---|---|---|---|---|---|
| short | 1-kb windows | depthtrace | 1.45 (1.46, 29) | 0.90 (1.66, 42) |  |
| short | 1-kb windows | pandepth | 2.25 (2.25, 125) | 1.57 (2.83, 126) | same numbers |
| short | 1-kb windows, mates once | depthtrace | 1.49 (1.49, 28) | 0.88 (1.66, 42) |  |
| short | 1-kb windows, mates once | mosdepth | 2.35 (2.34, 81) | 2.32 (3.05, 81) | other definition |
| short | every position, text | depthtrace | 1.88 (1.75, 38) | 1.12 (1.80, 49) |  |
| short | every position, text | samtools | 3.05 (2.85, 3) | 2.45 (3.87, 4) | same numbers |
| short | 500 regions of 300 bp | depthtrace | 0.37 (0.37, 16) | 0.22 (0.39, 21) |  |
| short | 500 regions of 300 bp | pandepth | 0.48 (0.47, 120) | 0.42 (0.70, 122) | same numbers |
| short | 500 regions of 300 bp | mosdepth | 2.30 (2.29, 80) | 2.28 (3.03, 81) | other definition |
| long | 1-kb windows | depthtrace | 0.77 (0.77, 30) | 0.47 (0.84, 39) |  |
| long | 1-kb windows | pandepth | 1.57 (1.56, 123) | 1.11 (1.71, 124) | same numbers |
| long | 1-kb windows, mates once | depthtrace | 0.85 (0.86, 31) | 0.50 (0.92, 41) |  |
| long | 1-kb windows, mates once | mosdepth | 1.34 (1.33, 43) | 1.19 (1.58, 44) | other definition |
| long | every position, text | depthtrace | 1.22 (1.15, 39) | 0.76 (1.24, 57) |  |
| long | every position, text | samtools | 2.01 (1.91, 7) | 1.35 (2.18, 8) | same numbers |
| long | 500 regions of 300 bp | depthtrace | 0.75 (0.75, 36) | 0.48 (0.83, 42) |  |
| long | 500 regions of 300 bp | pandepth | 1.33 (1.32, 138) | 1.04 (1.76, 139) | same numbers |
| long | 500 regions of 300 bp | mosdepth | 1.31 (1.31, 43) | 1.17 (1.57, 44) | other definition |

Medians; the programs take turns. samtools and mosdepth get one extra thread in the column of two threads, PanDepth and depthtrace two.

## w9 the same work with other tools, CRAM input

| data | work | program | 1 thread: wall s (CPU s, RSS MB) | 2 threads: wall s (CPU s, RSS MB) | result |
|---|---|---|---|---|---|
| BAM | 1-kb windows | depthtrace | 0.77 (0.77, 28) | 0.43 (0.80, 47) |  |
| BAM | 1-kb windows | pandepth | 1.26 (1.26, 125) | 0.99 (1.69, 126) | same numbers |
| BAM | 1-kb windows, mates once | depthtrace | 0.84 (0.84, 29) | 0.46 (0.86, 46) |  |
| BAM | 1-kb windows, mates once | mosdepth | 1.35 (1.35, 81) | 1.41 (2.12, 81) | other definition |
| BAM | every position, text | depthtrace | 1.20 (1.09, 43) | 0.76 (1.12, 63) |  |
| BAM | every position, text | samtools | 1.99 (1.86, 3) | 1.70 (2.65, 4) | same numbers |
| BAM | 500 regions of 300 bp | depthtrace | 0.21 (0.21, 15) | 0.12 (0.22, 19) |  |
| BAM | 500 regions of 300 bp | pandepth | 0.28 (0.27, 120) | 0.29 (0.45, 121) | same numbers |
| BAM | 500 regions of 300 bp | mosdepth | 1.31 (1.31, 80) | 1.35 (2.04, 81) | other definition |
| CRAM 3.0 | 1-kb windows | depthtrace | 0.43 (0.42, 47) | 0.26 (0.46, 56) |  |
| CRAM 3.0 | 1-kb windows | pandepth | 0.78 (0.77, 129) | 0.60 (0.89, 155) | same numbers |
| CRAM 3.0 | 1-kb windows, mates once | depthtrace | 0.69 (0.69, 43) | 0.39 (0.72, 57) |  |
| CRAM 3.0 | 1-kb windows, mates once | mosdepth | 1.24 (1.24, 86) | 1.01 (1.31, 97) | other definition |
| CRAM 3.0 | every position, text | depthtrace | 0.82 (0.70, 79) | 0.54 (0.73, 92) |  |
| CRAM 3.0 | every position, text | samtools | 1.45 (1.33, 8) | 1.24 (1.57, 18) | same numbers |
| CRAM 3.0 | 500 regions of 300 bp | depthtrace | 0.31 (0.31, 32) | 0.20 (0.33, 38) |  |
| CRAM 3.0 | 500 regions of 300 bp | pandepth | 0.41 (0.40, 125) | 0.36 (0.50, 145) | same numbers |
| CRAM 3.0 | 500 regions of 300 bp | mosdepth | 1.19 (1.18, 86) | 0.96 (1.25, 97) | other definition |
| CRAM 3.1 | 1-kb windows | depthtrace | 0.39 (0.38, 45) | 0.21 (0.40, 56) |  |
| CRAM 3.1 | 1-kb windows | pandepth | 0.73 (0.72, 128) | 0.54 (0.80, 154) | same numbers |
| CRAM 3.1 | 1-kb windows, mates once | depthtrace | 0.86 (0.86, 53) | 0.47 (0.89, 67) |  |
| CRAM 3.1 | 1-kb windows, mates once | mosdepth | 1.49 (1.49, 86) | 1.27 (1.56, 97) | other definition |
| CRAM 3.1 | every position, text | depthtrace | 0.79 (0.67, 81) | 0.50 (0.69, 94) |  |
| CRAM 3.1 | every position, text | samtools | 1.43 (1.28, 7) | 1.26 (1.53, 16) | same numbers |
| CRAM 3.1 | 500 regions of 300 bp | depthtrace | 0.31 (0.30, 33) | 0.19 (0.32, 38) |  |
| CRAM 3.1 | 500 regions of 300 bp | pandepth | 0.39 (0.38, 123) | 0.35 (0.49, 144) | same numbers |
| CRAM 3.1 | 500 regions of 300 bp | mosdepth | 1.46 (1.45, 86) | 1.23 (1.54, 97) | other definition |

Medians; the programs take turns. samtools and mosdepth get one extra thread in the column of two threads, PanDepth and depthtrace two.

## w10 the tasks of the test report, this build against earlier ones

| data | work | this: 1 thread, 2 threads, s (RSS MB) | 2.4.0: 1 thread, 2 threads, s (RSS MB) | change of time | same numbers |
|---|---|---|---|---|---|
| short | 1-kb windows | 1.429, 0.864 (43) | 1.442, 0.858 (41) | -1%, +1% | yes |
| short | overlap of mates once | 1.512, 0.970 (42) | 1.522, 0.952 (41) | -1%, +2% | yes |
| short | 500 regions of 300 bp | 0.379, 0.222 (22) | 0.378, 0.215 (22) | +0%, +3% | yes |
| short | figure of 20 Mb, SVG | 1.471, 0.890 (40) | 1.470, 0.977 (39) | +0%, -9% |  |
| short | two rules | 1.772, 1.056 (66) | 2.047, 1.236 (82) | -13%, -15% | yes |
| short | scan of five rules | 1.811, 0.987 (96) | 3.501, 1.914 (435) | -48%, -48% | yes |
| short | every position | 2.047, 1.084 (45) | 2.026, 1.095 (45) | +1%, -1% | yes |
| short | base quality >= 20 | 1.639, 0.909 (60) | 1.668, 0.979 (59) | -2%, -7% | yes |
| long | 1-kb windows | 0.778, 0.486 (39) | 0.775, 0.668 (41) | +0%, -27% | yes |
| long | overlap of mates once | 0.888, 0.526 (44) | 0.878, 0.525 (42) | +1%, +0% | yes |
| long | 500 regions of 300 bp | 0.766, 0.485 (42) | 0.766, 0.486 (41) | -0%, -0% | yes |
| long | figure of 10 Mb, SVG | 0.788, 0.466 (40) | 0.786, 0.477 (39) | +0%, -2% |  |
| long | two rules | 0.906, 0.527 (60) | 1.008, 0.586 (88) | -10%, -10% | yes |
| long | scan of five rules | 1.626, 0.930 (206) | 3.775, 2.407 (621) | -57%, -61% | yes |
| long | every position | 1.127, 0.768 (46) | 1.144, 0.619 (44) | -1%, +24% | yes |
| long | base quality >= 20 | 1.155, 0.650 (55) | 1.149, 0.670 (54) | +1%, -3% | yes |
| short, binned qualities | 1-kb windows | 0.791, 0.432 (46) | 0.787, 0.433 (44) | +0%, -0% | yes |
| short, binned qualities | overlap of mates once | 0.859, 0.487 (46) | 0.872, 0.466 (44) | -1%, +5% | yes |
| short, binned qualities | 500 regions of 300 bp | 0.209, 0.124 (18) | 0.207, 0.126 (18) | +1%, -2% | yes |
| short, binned qualities | figure of 20 Mb, SVG | 0.819, 0.448 (45) | 0.822, 0.451 (42) | -0%, -1% |  |
| short, binned qualities | two rules | 1.051, 0.567 (69) | 1.300, 0.710 (84) | -19%, -20% | yes |
| short, binned qualities | scan of five rules | 1.174, 0.646 (95) | 2.932, 1.605 (502) | -60%, -60% | yes |
| short, binned qualities | every position | 1.390, 0.744 (51) | 1.398, 0.748 (44) | -1%, -1% | yes |
| short, binned qualities | base quality >= 20 | 1.022, 0.565 (64) | 1.051, 0.568 (65) | -3%, -0% | yes |
| CRAM 3.0 | 1-kb windows | 0.423, 0.247 (56) | 0.572, 0.319 (120) | -26%, -23% | yes |
| CRAM 3.0 | overlap of mates once | 0.705, 0.389 (57) | 0.893, 0.489 (121) | -21%, -20% | yes |
| CRAM 3.0 | 500 regions of 300 bp | 0.327, 0.197 (37) | 0.408, 0.272 (72) | -20%, -27% | yes |
| CRAM 3.0 | figure of 20 Mb, SVG | 0.443, 0.258 (57) | 0.593, 0.332 (108) | -25%, -22% |  |
| CRAM 3.0 | two rules | 0.629, 0.358 (89) | 1.012, 0.586 (146) | -38%, -39% | yes |
| CRAM 3.0 | scan of five rules | 0.995, 0.543 (108) | 2.916, 1.644 (515) | -66%, -67% | yes |
| CRAM 3.0 | every position | 1.006, 0.535 (68) | 1.158, 0.611 (97) | -13%, -13% | yes |
| CRAM 3.0 | base quality >= 20 | 1.828, 0.986 (99) | 2.505, 1.365 (174) | -27%, -28% | yes |
| CRAM 3.1 | 1-kb windows | 0.396, 0.228 (60) | 0.548, 0.309 (108) | -28%, -26% | yes |
| CRAM 3.1 | overlap of mates once | 0.863, 0.483 (69) | 1.408, 0.772 (139) | -39%, -37% | yes |
| CRAM 3.1 | 500 regions of 300 bp | 0.306, 0.187 (38) | 0.397, 0.253 (71) | -23%, -26% | yes |
| CRAM 3.1 | figure of 20 Mb, SVG | 0.417, 0.238 (54) | 0.574, 0.322 (109) | -27%, -26% |  |
| CRAM 3.1 | two rules | 0.599, 0.345 (95) | 0.992, 0.575 (138) | -40%, -40% | yes |
| CRAM 3.1 | scan of five rules | 1.194, 0.646 (121) | 3.552, 1.901 (498) | -66%, -66% | yes |
| CRAM 3.1 | every position | 0.984, 0.523 (71) | 1.136, 0.612 (94) | -13%, -15% | yes |
| CRAM 3.1 | base quality >= 20 | 1.322, 0.701 (98) | 2.411, 1.316 (190) | -45%, -47% | yes |

Medians of wall time; the builds take turns. The change is given for one and for two threads; memory for two.
