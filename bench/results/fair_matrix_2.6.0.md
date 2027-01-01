# depthtrace fair performance matrix

depthtrace 2.6.0, 2 CPU cores (Intel Xeon, Sapphire Rapids, 2.3 GHz), median of 5 repetitions (w8, w9) or 7 (w10; one region: 35). Files in the page cache. samtools development version 327f095 after 1.25, mosdepth 0.3.15, PanDepth 2.26, all with libdeflate.

## w8 the same work with other tools

| data | work | program | 1 thread: wall s (CPU s, RSS MB) | 2 threads: wall s (CPU s, RSS MB) | result |
|---|---|---|---|---|---|
| short | 1-kb windows | depthtrace | 1.48 (1.47, 20) | 0.73 (1.43, 23) |  |
| short | 1-kb windows | pandepth | 2.26 (2.24, 125) | 1.59 (2.85, 126) | same numbers |
| short | 1-kb windows, mates once | depthtrace | 1.48 (1.49, 18) | 0.79 (1.51, 22) |  |
| short | 1-kb windows, mates once | mosdepth | 2.35 (2.34, 81) | 2.37 (3.19, 82) | other definition |
| short | every position, text | depthtrace | 1.96 (1.81, 42) | 1.19 (1.91, 52) |  |
| short | every position, text | samtools | 3.20 (3.03, 3) | 2.47 (3.81, 4) | same numbers |
| short | 500 regions of 300 bp | depthtrace | 0.35 (0.34, 15) | 0.19 (0.35, 17) |  |
| short | 500 regions of 300 bp | pandepth | 0.47 (0.46, 120) | 0.41 (0.68, 122) | same numbers |
| short | 500 regions of 300 bp | mosdepth | 2.25 (2.24, 80) | 2.19 (2.90, 81) | other definition |
| long | 1-kb windows | depthtrace | 0.75 (0.76, 24) | 0.43 (0.80, 28) |  |
| long | 1-kb windows | pandepth | 1.52 (1.52, 123) | 1.08 (1.66, 124) | same numbers |
| long | 1-kb windows, mates once | depthtrace | 0.87 (0.87, 24) | 0.49 (0.91, 28) |  |
| long | 1-kb windows, mates once | mosdepth | 1.31 (1.31, 43) | 1.18 (1.57, 44) | other definition |
| long | every position, text | depthtrace | 1.16 (1.10, 38) | 0.65 (1.09, 45) |  |
| long | every position, text | samtools | 1.90 (1.81, 7) | 1.35 (2.16, 8) | same numbers |
| long | 500 regions of 300 bp | depthtrace | 0.75 (0.74, 23) | 0.43 (0.79, 28) |  |
| long | 500 regions of 300 bp | pandepth | 1.26 (1.25, 138) | 0.99 (1.68, 140) | same numbers |
| long | 500 regions of 300 bp | mosdepth | 1.23 (1.23, 43) | 1.12 (1.48, 44) | other definition |

Medians; the programs take turns. samtools and mosdepth get one extra thread in the column of two threads, PanDepth and depthtrace two.

## w9 the same work with other tools, CRAM input

| data | work | program | 1 thread: wall s (CPU s, RSS MB) | 2 threads: wall s (CPU s, RSS MB) | result |
|---|---|---|---|---|---|
| BAM | 1-kb windows | depthtrace | 0.78 (0.78, 19) | 0.40 (0.77, 23) |  |
| BAM | 1-kb windows | pandepth | 1.27 (1.26, 125) | 1.00 (1.71, 126) | same numbers |
| BAM | 1-kb windows, mates once | depthtrace | 0.84 (0.83, 18) | 0.44 (0.85, 22) |  |
| BAM | 1-kb windows, mates once | mosdepth | 1.34 (1.33, 81) | 1.40 (2.10, 81) | other definition |
| BAM | every position, text | depthtrace | 1.30 (1.15, 44) | 0.77 (1.18, 51) |  |
| BAM | every position, text | samtools | 2.02 (1.85, 3) | 1.69 (2.60, 4) | same numbers |
| BAM | 500 regions of 300 bp | depthtrace | 0.20 (0.20, 15) | 0.11 (0.20, 18) |  |
| BAM | 500 regions of 300 bp | pandepth | 0.28 (0.27, 120) | 0.28 (0.44, 121) | same numbers |
| BAM | 500 regions of 300 bp | mosdepth | 1.27 (1.27, 80) | 1.32 (1.99, 81) | other definition |
| CRAM 3.0 | 1-kb windows | depthtrace | 0.40 (0.39, 26) | 0.21 (0.41, 41) |  |
| CRAM 3.0 | 1-kb windows | pandepth | 0.79 (0.78, 129) | 0.60 (0.90, 156) | same numbers |
| CRAM 3.0 | 1-kb windows, mates once | depthtrace | 0.68 (0.68, 25) | 0.37 (0.70, 43) |  |
| CRAM 3.0 | 1-kb windows, mates once | mosdepth | 1.28 (1.27, 86) | 1.04 (1.38, 97) | other definition |
| CRAM 3.0 | every position, text | depthtrace | 0.91 (0.77, 56) | 0.55 (0.78, 92) |  |
| CRAM 3.0 | every position, text | samtools | 1.49 (1.33, 8) | 1.29 (1.67, 18) | same numbers |
| CRAM 3.0 | 500 regions of 300 bp | depthtrace | 0.28 (0.27, 32) | 0.18 (0.30, 37) |  |
| CRAM 3.0 | 500 regions of 300 bp | pandepth | 0.42 (0.41, 125) | 0.40 (0.54, 145) | same numbers |
| CRAM 3.0 | 500 regions of 300 bp | mosdepth | 1.19 (1.18, 86) | 0.97 (1.31, 97) | other definition |
| CRAM 3.1 | 1-kb windows | depthtrace | 0.37 (0.36, 26) | 0.21 (0.38, 43) |  |
| CRAM 3.1 | 1-kb windows | pandepth | 0.73 (0.72, 128) | 0.56 (0.81, 154) | same numbers |
| CRAM 3.1 | 1-kb windows, mates once | depthtrace | 0.83 (0.83, 31) | 0.45 (0.86, 56) |  |
| CRAM 3.1 | 1-kb windows, mates once | mosdepth | 1.46 (1.45, 86) | 1.27 (1.58, 97) | other definition |
| CRAM 3.1 | every position, text | depthtrace | 0.90 (0.73, 59) | 0.54 (0.76, 102) |  |
| CRAM 3.1 | every position, text | samtools | 1.44 (1.28, 7) | 1.31 (1.60, 17) | same numbers |
| CRAM 3.1 | 500 regions of 300 bp | depthtrace | 0.28 (0.27, 32) | 0.19 (0.32, 36) |  |
| CRAM 3.1 | 500 regions of 300 bp | pandepth | 0.41 (0.40, 123) | 0.44 (0.59, 142) | same numbers |
| CRAM 3.1 | 500 regions of 300 bp | mosdepth | 1.54 (1.53, 86) | 1.40 (1.77, 97) | other definition |

Medians; the programs take turns. samtools and mosdepth get one extra thread in the column of two threads, PanDepth and depthtrace two.

## w10 the tasks of the test report, this build against earlier ones

| data | work | this: 1 thread, 2 threads, s (RSS MB) | 2.5.0: 1 thread, 2 threads, s (RSS MB) | change of time | same numbers |
|---|---|---|---|---|---|
| short | 1-kb windows | 1.394, 0.724 (23) | 1.381, 0.775 (43) | +1%, -6% | yes |
| short | overlap of mates once | 1.425, 0.738 (23) | 1.419, 0.840 (42) | +0%, -12% | yes |
| short | 500 regions of 300 bp | 0.346, 0.185 (17) | 0.356, 0.204 (21) | -3%, -9% | yes |
| short | one region of 100 kb | 0.016, 0.012 (16) | 0.017, 0.016 (16) | -8%, -21% | yes |
| short | figure of 20 Mb, SVG | 1.432, 0.736 (21) | 1.423, 0.801 (40) | +1%, -8% |  |
| short | two rules | 1.804, 0.964 (62) | 1.762, 1.044 (70) | +2%, -8% | yes |
| short | scan of five rules | 1.894, 0.977 (64) | 1.905, 1.026 (97) | -1%, -5% | yes |
| short | every position | 2.092, 1.085 (32) | 2.028, 1.093 (46) | +3%, -1% | yes |
| short | base quality >= 20 | 1.613, 0.841 (26) | 1.622, 0.890 (58) | -1%, -6% | yes |
| long | 1-kb windows | 0.786, 0.455 (27) | 0.776, 0.477 (41) | +1%, -5% | yes |
| long | overlap of mates once | 0.880, 0.523 (29) | 0.869, 0.513 (42) | +1%, +2% | yes |
| long | 500 regions of 300 bp | 0.786, 0.443 (28) | 0.767, 0.491 (42) | +3%, -10% | yes |
| long | one region of 100 kb | 0.043, 0.044 (16) | 0.060, 0.051 (21) | -29%, -13% | yes |
| long | figure of 10 Mb, SVG | 0.786, 0.450 (26) | 0.765, 0.460 (41) | +3%, -2% |  |
| long | two rules | 0.877, 0.500 (50) | 0.888, 0.526 (63) | -1%, -5% | yes |
| long | scan of five rules | 1.623, 0.912 (195) | 1.625, 0.914 (201) | -0%, -0% | yes |
| long | every position | 1.086, 0.595 (43) | 1.084, 0.622 (47) | +0%, -4% | yes |
| long | base quality >= 20 | 1.134, 0.629 (38) | 1.102, 0.636 (55) | +3%, -1% | yes |
| short, binned qualities | 1-kb windows | 0.768, 0.400 (23) | 0.768, 0.431 (46) | -0%, -7% | yes |
| short, binned qualities | overlap of mates once | 0.836, 0.441 (23) | 0.837, 0.450 (47) | -0%, -2% | yes |
| short, binned qualities | 500 regions of 300 bp | 0.203, 0.111 (17) | 0.204, 0.122 (19) | -0%, -9% | yes |
| short, binned qualities | one region of 100 kb | 0.011, 0.009 (16) | 0.012, 0.011 (14) | -5%, -22% | yes |
| short, binned qualities | figure of 20 Mb, SVG | 0.800, 0.417 (21) | 0.786, 0.440 (45) | +2%, -5% |  |
| short, binned qualities | two rules | 1.052, 0.577 (63) | 1.035, 0.576 (69) | +2%, +0% | yes |
| short, binned qualities | scan of five rules | 1.197, 0.629 (65) | 1.249, 0.658 (96) | -4%, -4% | yes |
| short, binned qualities | every position | 1.382, 0.704 (32) | 1.381, 0.759 (49) | +0%, -7% | yes |
| short, binned qualities | base quality >= 20 | 1.044, 0.533 (25) | 1.014, 0.562 (64) | +3%, -5% | yes |
| CRAM 3.0 | 1-kb windows | 0.399, 0.216 (44) | 0.440, 0.247 (57) | -9%, -13% | yes |
| CRAM 3.0 | overlap of mates once | 0.686, 0.382 (46) | 0.717, 0.403 (60) | -4%, -5% | yes |
| CRAM 3.0 | 500 regions of 300 bp | 0.286, 0.195 (37) | 0.337, 0.216 (39) | -15%, -10% | yes |
| CRAM 3.0 | one region of 100 kb | 0.011, 0.011 (18) | 0.011, 0.012 (17) | -4%, -8% | yes |
| CRAM 3.0 | figure of 20 Mb, SVG | 0.420, 0.233 (42) | 0.460, 0.258 (53) | -9%, -9% |  |
| CRAM 3.0 | two rules | 0.625, 0.369 (91) | 0.656, 0.377 (88) | -5%, -2% | yes |
| CRAM 3.0 | scan of five rules | 1.091, 0.612 (90) | 1.162, 0.672 (108) | -6%, -9% | yes |
| CRAM 3.0 | every position | 1.122, 0.560 (48) | 1.127, 0.588 (69) | -0%, -5% | yes |
| CRAM 3.0 | base quality >= 20 | 1.848, 1.012 (74) | 1.965, 1.071 (100) | -6%, -6% | yes |
| CRAM 3.1 | 1-kb windows | 0.369, 0.207 (42) | 0.409, 0.227 (56) | -10%, -9% | yes |
| CRAM 3.1 | overlap of mates once | 0.860, 0.473 (53) | 0.880, 0.486 (69) | -2%, -3% | yes |
| CRAM 3.1 | 500 regions of 300 bp | 0.255, 0.173 (36) | 0.306, 0.187 (37) | -17%, -8% | yes |
| CRAM 3.1 | one region of 100 kb | 0.010, 0.010 (17) | 0.009, 0.010 (15) | +3%, -6% | yes |
| CRAM 3.1 | figure of 20 Mb, SVG | 0.387, 0.215 (40) | 0.428, 0.238 (53) | -10%, -9% |  |
| CRAM 3.1 | two rules | 0.603, 0.351 (90) | 0.612, 0.349 (93) | -2%, +1% | yes |
| CRAM 3.1 | scan of five rules | 1.228, 0.672 (100) | 1.309, 0.690 (119) | -6%, -3% | yes |
| CRAM 3.1 | every position | 1.059, 0.579 (46) | 1.048, 0.568 (70) | +1%, +2% | yes |
| CRAM 3.1 | base quality >= 20 | 1.290, 0.680 (64) | 1.483, 0.741 (96) | -13%, -8% | yes |

Medians of wall time; the builds take turns. The change is given for one and for two threads; memory for two.

## Memory by the number of threads, 1-kb windows

Peak resident set in MB, version 2.5.0 → this one, median of 7 runs (short reads with binned qualities; long reads).

| threads | BAM | CRAM 3.1 | long |
|---|---|---|---|
| 1 | 28 → 20 | 46 → 26 | 30 → 25 |
| 2 | 46 → 23 | 57 → 42 | 41 → 29 |
| 4 | 62 → 31 | 80 → 56 | 55 → 40 |
| 8 | 87 → 45 | 112 → 70 | 88 → 64 |
| 15 | 90 → 45 | 111 → 66 | 92 → 62 |
