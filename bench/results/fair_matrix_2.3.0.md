# depthtrace fair performance matrix

depthtrace 2.3.0, 2 CPU cores, 5 repetitions (median), threads 2

All data are simulated (30×): short = random bases and qualities; real = reads copied from a reference, qualities in four bins; long = nanopore-like.
w8 was repeated after the last change (how far apart BED regions share a task), which does not touch the work of w7.

## w7 this build against earlier ones

| data | work | threads | this: wall s (CPU s, RSS MB) | 2.2.0: wall s (CPU s, RSS MB) | speedup | same output |
|---|---|---|---|---|---|---|
| short | windows, 1 kb | 1 | 1.11 (1.12, 28) | 1.10 (1.10, 27) | 1.0× | True |
| short | windows, 1 kb | 2 | 0.60 (1.12, 42) | 0.59 (1.11, 42) | 1.0× | True |
| short | windows, 100 bp | 1 | 1.17 (1.17, 39) | 1.17 (1.17, 37) | 1.0× | True |
| short | windows, 100 bp | 2 | 0.62 (1.16, 56) | 0.63 (1.17, 54) | 1.0× | True |
| short | windows, 1 kb, -bq 20 | 1 | 1.41 (1.41, 38) | 1.41 (1.40, 38) | 1.0× | True |
| short | windows, 1 kb, -bq 20 | 2 | 0.82 (1.52, 59) | 0.80 (1.50, 56) | 1.0× | True |
| short | sliding windows, 1 kb every 200 bp | 1 | 1.14 (1.15, 34) | 1.24 (1.24, 31) | 1.1× | True |
| short | sliding windows, 1 kb every 200 bp | 2 | 0.65 (1.21, 54) | 0.67 (1.27, 49) | 1.0× | True |
| short | every position | 1 | 1.63 (1.62, 30) | 1.64 (1.63, 28) | 1.0× | True |
| short | every position | 2 | 0.88 (1.63, 45) | 0.89 (1.64, 44) | 1.0× | True |
| short | index | 1 | 1.15 (1.15, 17) | 1.16 (1.15, 15) | 1.0× | True |
| short | index | 2 | 0.62 (1.19, 21) | 0.62 (1.19, 19) | 1.0× | True |
| short | compare q=30,P, tracks | 1 | 1.55 (1.55, 34) | 1.48 (1.47, 32) | 1.0× | True |
| short | compare q=30,P, tracks | 2 | 0.80 (1.56, 54) | 0.77 (1.49, 45) | 1.0× | True |
| short | compare q=30,P, 1 kb | 1 | 1.51 (1.52, 72) | 1.44 (1.44, 70) | 1.0× | True |
| short | compare q=30,P, 1 kb | 2 | 0.83 (1.55, 88) | 0.81 (1.51, 82) | 1.0× | True |
| short | compare bq=20, 1 kb | 1 | 1.98 (1.98, 71) | 1.88 (1.88, 72) | 0.9× | True |
| short | compare bq=20, 1 kb | 2 | 1.07 (2.02, 90) | 1.03 (1.95, 89) | 1.0× | True |
| short | 100 figures | 1 | 0.41 (0.40, 144) | 0.40 (0.40, 141) | 1.0× | True |
| short | 100 figures | 2 | 0.24 (0.43, 150) | 0.23 (0.43, 147) | 1.0× | True |
| short | viewer, whole chr1: first view | 2 | 638 ms | 661 ms | 1.0× | True |
| short | viewer, whole chr1: MAPQ >= 30 | 2 | 22 ms | 21 ms | 1.0× | True |
| short | viewer, whole chr1: MAPQ >= 20 | 2 | 21 ms | 23 ms | 1.1× | True |
| short | viewer, whole chr1: 100 bp windows | 2 | 23 ms | 23 ms | 1.0× | True |
| short | viewer, whole chr1: against MAPQ >= 30 | 2 | 111 ms | 101 ms | 0.9× | True |
| long | windows, 1 kb | 1 | 0.63 (0.62, 30) | 0.63 (0.63, 28) | 1.0× | True |
| long | windows, 1 kb | 2 | 0.39 (0.71, 42) | 0.38 (0.67, 40) | 1.0× | True |
| long | windows, 100 bp | 1 | 0.65 (0.65, 36) | 0.65 (0.65, 35) | 1.0× | True |
| long | windows, 100 bp | 2 | 0.38 (0.70, 44) | 0.38 (0.70, 43) | 1.0× | True |
| long | windows, 1 kb, -bq 20 | 1 | 0.89 (0.89, 43) | 0.88 (0.88, 41) | 1.0× | True |
| long | windows, 1 kb, -bq 20 | 2 | 0.55 (1.01, 55) | 0.52 (0.98, 54) | 1.0× | True |
| long | sliding windows, 1 kb every 200 bp | 1 | 0.63 (0.62, 35) | 0.66 (0.66, 33) | 1.0× | True |
| long | sliding windows, 1 kb every 200 bp | 2 | 0.38 (0.69, 44) | 0.40 (0.73, 42) | 1.1× | True |
| long | every position | 1 | 0.88 (0.88, 30) | 0.89 (0.89, 29) | 1.0× | True |
| long | every position | 2 | 0.50 (0.91, 44) | 0.50 (0.91, 44) | 1.0× | True |
| long | index | 1 | 0.64 (0.64, 27) | 0.65 (0.64, 26) | 1.0× | True |
| long | index | 2 | 0.36 (0.66, 35) | 0.36 (0.66, 34) | 1.0× | True |
| long | compare q=30,P, tracks | 1 | 1.67 (1.68, 79) | 1.65 (1.65, 77) | 1.0× | True |
| long | compare q=30,P, tracks | 2 | 0.96 (1.79, 144) | 0.95 (1.77, 139) | 1.0× | True |
| long | compare q=30,P, 1 kb | 1 | 0.80 (0.79, 58) | 0.76 (0.76, 57) | 1.0× | True |
| long | compare q=30,P, 1 kb | 2 | 0.46 (0.82, 92) | 0.46 (0.81, 90) | 1.0× | True |
| long | compare bq=20, 1 kb | 1 | 1.70 (1.71, 123) | 1.14 (1.15, 67) | 0.7× | True |
| long | compare bq=20, 1 kb | 2 | 1.02 (1.84, 220) | 0.72 (1.29, 114) | 0.7× | True |
| long | 100 figures | 1 | 0.77 (0.77, 150) | 0.77 (0.77, 149) | 1.0× | True |
| long | 100 figures | 2 | 0.48 (0.87, 158) | 0.46 (0.87, 158) | 1.0× | True |
| long | viewer, whole chrL: first view | 2 | 387 ms | 401 ms | 1.0× | True |
| long | viewer, whole chrL: MAPQ >= 30 | 2 | 19 ms | 16 ms | 0.8× | True |
| long | viewer, whole chrL: MAPQ >= 20 | 2 | 16 ms | 19 ms | 1.2× | True |
| long | viewer, whole chrL: 100 bp windows | 2 | 16 ms | 16 ms | 1.0× | True |
| long | viewer, whole chrL: against MAPQ >= 30 | 2 | 47 ms | 47 ms | 1.0× | True |
| real | windows, 1 kb | 1 | 0.59 (0.59, 29) | 0.60 (0.60, 28) | 1.0× | True |
| real | windows, 1 kb | 2 | 0.34 (0.63, 45) | 0.35 (0.65, 44) | 1.0× | True |
| real | windows, 100 bp | 1 | 0.67 (0.66, 35) | 0.67 (0.67, 35) | 1.0× | True |
| real | windows, 100 bp | 2 | 0.37 (0.69, 54) | 0.37 (0.69, 53) | 1.0× | True |
| real | windows, 1 kb, -bq 20 | 1 | 0.89 (0.89, 41) | 0.88 (0.88, 39) | 1.0× | True |
| real | windows, 1 kb, -bq 20 | 2 | 0.52 (0.99, 64) | 0.52 (0.97, 63) | 1.0× | True |
| real | sliding windows, 1 kb every 200 bp | 1 | 0.65 (0.64, 34) | 0.74 (0.74, 33) | 1.1× | True |
| real | sliding windows, 1 kb every 200 bp | 2 | 0.35 (0.67, 53) | 0.39 (0.74, 52) | 1.1× | True |
| real | every position | 1 | 1.11 (1.09, 28) | 1.11 (1.09, 27) | 1.0× | True |
| real | every position | 2 | 0.62 (1.12, 42) | 0.60 (1.11, 43) | 1.0× | True |
| real | index | 1 | 0.66 (0.65, 17) | 0.66 (0.65, 16) | 1.0× | True |
| real | index | 2 | 0.39 (0.71, 23) | 0.38 (0.70, 22) | 1.0× | True |
| real | compare q=30,P, tracks | 1 | 1.03 (1.04, 35) | 0.98 (0.98, 33) | 0.9× | True |
| real | compare q=30,P, tracks | 2 | 0.55 (1.07, 56) | 0.52 (1.01, 51) | 0.9× | True |
| real | compare q=30,P, 1 kb | 1 | 1.01 (1.01, 73) | 0.96 (0.96, 70) | 1.0× | True |
| real | compare q=30,P, 1 kb | 2 | 0.57 (1.05, 83) | 0.55 (1.00, 81) | 1.0× | True |
| real | compare bq=20, 1 kb | 1 | 1.47 (1.47, 74) | 1.40 (1.39, 73) | 0.9× | True |
| real | compare bq=20, 1 kb | 2 | 0.80 (1.52, 89) | 0.76 (1.44, 87) | 0.9× | True |
| real | 100 figures | 1 | 0.30 (0.30, 145) | 0.29 (0.29, 143) | 1.0× | True |
| real | 100 figures | 2 | 0.17 (0.31, 151) | 0.17 (0.31, 149) | 1.0× | True |
| real | viewer, whole chr1: first view | 2 | 370 ms | 375 ms | 1.0× | True |
| real | viewer, whole chr1: MAPQ >= 30 | 2 | 21 ms | 21 ms | 1.0× | True |
| real | viewer, whole chr1: MAPQ >= 20 | 2 | 21 ms | 21 ms | 1.0× | True |
| real | viewer, whole chr1: 100 bp windows | 2 | 23 ms | 23 ms | 1.0× | True |
| real | viewer, whole chr1: against MAPQ >= 30 | 2 | 106 ms | 102 ms | 1.0× | True |

Medians; the builds take turns. Same output = equal text after decompression (viewer: equal results).

## w8 the same work with other tools

| data | work | program | 1 thread: wall s (CPU s, RSS MB) | 2 threads: wall s (CPU s, RSS MB) | result |
|---|---|---|---|---|---|
| short | 1-kb windows | depthtrace | 1.13 (1.13, 27) | 0.62 (1.15, 41) |  |
| short | 1-kb windows | pandepth | 1.81 (1.81, 125) | 1.32 (2.29, 126) | same numbers |
| short | 1-kb windows, mates once | depthtrace | 1.19 (1.19, 26) | 0.65 (1.21, 40) |  |
| short | 1-kb windows, mates once | mosdepth | 1.89 (1.89, 81) | 1.77 (2.32, 81) | other definition |
| short | every position, text | depthtrace | 1.54 (1.41, 43) | 0.95 (1.48, 50) |  |
| short | every position, text | samtools | 2.34 (2.17, 3) | 1.78 (2.72, 4) | same numbers |
| short | 500 regions of 300 bp | depthtrace | 0.28 (0.28, 16) | 0.16 (0.29, 21) |  |
| short | 500 regions of 300 bp | pandepth | 0.40 (0.39, 120) | 0.37 (0.58, 121) | same numbers |
| short | 500 regions of 300 bp | mosdepth | 1.77 (1.76, 80) | 1.64 (2.18, 81) | other definition |
| long | 1-kb windows | depthtrace | 0.62 (0.62, 29) | 0.37 (0.67, 41) |  |
| long | 1-kb windows | pandepth | 1.24 (1.23, 123) | 0.89 (1.35, 124) | same numbers |
| long | 1-kb windows, mates once | depthtrace | 0.70 (0.69, 29) | 0.42 (0.77, 41) |  |
| long | 1-kb windows, mates once | mosdepth | 1.09 (1.08, 43) | 0.93 (1.24, 44) | other definition |
| long | every position, text | depthtrace | 1.00 (0.93, 37) | 0.59 (0.95, 49) |  |
| long | every position, text | samtools | 1.55 (1.46, 7) | 1.09 (1.69, 8) | same numbers |
| long | 500 regions of 300 bp | depthtrace | 0.62 (0.62, 33) | 0.40 (0.68, 40) |  |
| long | 500 regions of 300 bp | pandepth | 1.06 (1.06, 138) | 0.86 (1.44, 139) | same numbers |
| long | 500 regions of 300 bp | mosdepth | 1.06 (1.05, 43) | 0.94 (1.22, 44) | other definition |
| real | 1-kb windows | depthtrace | 0.63 (0.63, 28) | 0.35 (0.66, 44) |  |
| real | 1-kb windows | pandepth | 1.04 (1.04, 125) | 0.88 (1.44, 126) | same numbers |
| real | 1-kb windows, mates once | depthtrace | 0.68 (0.68, 27) | 0.38 (0.70, 44) |  |
| real | 1-kb windows, mates once | mosdepth | 1.12 (1.11, 81) | 1.04 (1.52, 81) | other definition |
| real | every position, text | depthtrace | 1.05 (0.92, 42) | 0.73 (1.00, 50) |  |
| real | every position, text | samtools | 1.61 (1.45, 3) | 1.64 (2.31, 4) | same numbers |
| real | 500 regions of 300 bp | depthtrace | 0.16 (0.16, 14) | 0.09 (0.17, 17) |  |
| real | 500 regions of 300 bp | pandepth | 0.25 (0.25, 120) | 0.28 (0.40, 121) | same numbers |
| real | 500 regions of 300 bp | mosdepth | 1.07 (1.06, 80) | 1.00 (1.48, 81) | other definition |

Medians; the programs take turns. samtools and mosdepth get one extra thread in the column of two threads, PanDepth and depthtrace two.

