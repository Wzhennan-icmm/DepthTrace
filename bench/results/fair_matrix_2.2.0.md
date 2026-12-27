# deptrace fair performance matrix

deptrace 2.2.0, 2 CPU cores, 3 repetitions (median), threads 2

## w1 two policies (window statistics, 1 kb, short reads)

| run | wall s | CPU s | peak RSS MB | blocks (unique) | disk read MB | output bytes |
|---|---|---|---|---|---|---|
| depth A + depth B | 1.75 | 3.28 | 43 | 40684 (40550) | 1214 | 500650 |
| compare A vs B | 1.22 | 2.28 | 87 | 21415 (20275) | 643 | 4085343 |

20000 windows; window sums of A and B identical in both: True.

## w2 first and repeated queries

| workload | page cache | walls s | mean ± SD s |
|---|---|---|---|
| depth_w1k | cold | 1.16, 1.07, 1.19 | 1.14 ± 0.06 |
| depth_w1k | warm | 1.04, 0.83, 0.92 | 0.93 ± 0.11 |
| compare | cold | 1.56, 1.54, 1.50 | 1.53 ± 0.03 |
| compare | warm | 1.18, 1.28, 1.20 | 1.22 ± 0.05 |

Cold: the BAM and its index dropped from the page cache (posix_fadvise DONTNEED) before every run.

## w3 viewer: fixed query sequence (12 shifted 500-kb views)

| memory (-cache) | phase | p50 ms | p95 ms | total s | hit rate |
|---|---|---|---|---|---|
| off | first | 31 | 42 | 0.38 | 0% |
| off | new_filter | 33 | 43 | 0.38 | 0% |
| off | again | 3 | 3 | 0.03 | 0% |
| 512 MB | first | 17 | 50 | 0.28 | 73% |
| 512 MB | new_filter | 8 | 13 | 0.11 | 100% |
| 512 MB | again | 3 | 3 | 0.03 | 0% |

Phases: first = 12 views stepping 125 kb (each overlaps the previous by 375 kb); new_filter = the same views with MAPQ ≥ 1 (results recomputed from what is in memory); again = the first views once more (served by the result cache).
Cancelled whole-chromosome job, -cache off: RSS 12 → 41 MB while running → 13 MB after cancel and GC (caches holding 0 of 0 MB); running jobs after cancel 0; goroutines 4 → 4.
Cancelled whole-chromosome job, -cache 512 MB: RSS 16 → 52 MB while running → 40 MB after cancel and GC (caches holding 27 of 512 MB); running jobs after cancel 0; goroutines 4 → 4.

## w4 batch figures (100 regions, SVG + per-base text)

| block cache | wall s | CPU s | peak RSS MB | bytes written | data digest |
|---|---|---|---|---|---|
| off | 0.37 | 0.67 | 31 | 57757860 | ab880a0698fe714b |
| 64 MB | 0.29 | 0.53 | 146 | 57757860 | ab880a0698fe714b |
| 256 MB | 0.39 | 0.74 | 308 | 57757860 | ab880a0698fe714b |

Figure data identical across cache settings: True.

## w5 per-base output (every position of chr1, BGZF)

| build | zlevel | wall s | CPU s | peak RSS MB | bytes | text digest |
|---|---|---|---|---|---|---|
| this | default | 1.01 | 1.86 | 40 | 37534140 | 7a75ab496dc0193d |
| this | 1 | 1.19 | 2.22 | 44 | 37534140 | 7a75ab496dc0193d |
| this | 5 | 1.31 | 2.46 | 45 | 37534140 | 7a75ab496dc0193d |
| 2.1.0 | default | 3.11 | 6.00 | 95 | 66169185 | 7a75ab496dc0193d |
| 2.1.0 | 1 | 3.28 | 6.23 | 101 | 66169185 | 7a75ab496dc0193d |
| 2.1.0 | 5 | 5.72 | 11.12 | 131 | 49152907 | 7a75ab496dc0193d |

## w6 threads and decode-once

| workload | threads | wall s | speedup | CPU s | peak RSS MB | blocks | unique | repeated |
|---|---|---|---|---|---|---|---|---|
| short_w1k | 1 | 1.57 | 1.00 | 1.58 | 27 | 20342 | 20275 | 67 |
| short_w1k | 2 | 0.87 | 1.80 | 1.64 | 43 | 20342 | 20275 | 67 |
| long_w1k | 1 | 0.80 | 1.00 | 0.81 | 31 | 8457 | 8288 | 169 |
| long_w1k | 2 | 0.53 | 1.53 | 0.98 | 40 | 8942 | 8288 | 654 |
| bed_dispersed | 1 | 1.49 | 1.00 | 1.51 | 39 | 20296 | 20275 | 21 |
| bed_dispersed | 2 | 1.02 | 1.46 | 1.90 | 48 | 20296 | 20275 | 21 |
| bed_overlapping | 1 | 0.21 | 1.00 | 0.20 | 18 | 2080 | 2041 | 39 |
| bed_overlapping | 2 | 0.12 | 1.77 | 0.19 | 22 | 2127 | 2041 | 86 |
| long_compare | 1 | 1.32 | 1.00 | 1.35 | 60 | 9362 | 8288 | 1074 |
| long_compare | 2 | 0.80 | 1.66 | 1.48 | 99 | 9362 | 8288 | 1074 |

blocks = BGZF blocks decompressed (repeats included); unique = distinct blocks; repeated = decompressed again (task boundaries, overlapping regions not served by the cache).

## w7 this build against earlier ones

| data | work | threads | this: wall s (CPU s, RSS MB) | 2.1.0: wall s (CPU s, RSS MB) | speedup | same output |
|---|---|---|---|---|---|---|
| short | windows, 1 kb | 1 | 1.43 (1.44, 28) | 2.78 (2.80, 38) | 1.9× | True |
| short | windows, 1 kb | 2 | 0.82 (1.56, 41) | 1.49 (2.80, 58) | 1.8× | True |
| short | windows, 100 bp | 1 | 1.42 (1.42, 38) | 3.22 (3.23, 62) | 2.3× | True |
| short | windows, 100 bp | 2 | 1.08 (2.04, 59) | 1.89 (3.58, 101) | 1.7× | True |
| short | windows, 1 kb, -bq 20 | 1 | 1.84 (1.85, 37) | 6.01 (6.02, 38) | 3.3× | True |
| short | windows, 1 kb, -bq 20 | 2 | 0.97 (1.81, 57) | 2.67 (4.97, 58) | 2.8× | True |
| short | every position | 1 | 1.94 (1.94, 29) | 5.67 (5.66, 56) | 2.9× | True |
| short | every position | 2 | 1.29 (2.41, 44) | 3.29 (6.31, 91) | 2.6× | True |
| short | index | 1 | 1.58 (1.58, 16) | 4.12 (4.12, 58) | 2.6× | True |
| short | index | 2 | 1.04 (1.91, 21) | 2.24 (4.34, 85) | 2.2× | True |
| short | compare q=30,P, tracks | 1 | 2.25 (2.24, 32) | 4.10 (4.12, 70) | 1.8× | True |
| short | compare q=30,P, tracks | 2 | 1.29 (2.50, 53) | 2.48 (4.77, 157) | 1.9× | True |
| short | compare q=30,P, 1 kb | 1 | 2.06 (2.08, 67) | 3.87 (3.87, 87) | 1.9× | True |
| short | compare q=30,P, 1 kb | 2 | 1.34 (2.51, 81) | 2.31 (4.26, 139) | 1.7× | True |
| short | compare bq=20, 1 kb | 1 | 2.81 (2.81, 70) | 10.39 (10.44, 88) | 3.7× | True |
| short | compare bq=20, 1 kb | 2 | 1.72 (3.25, 86) | 5.12 (9.81, 119) | 3.0× | True |
| short | 100 figures | 1 | 0.51 (0.51, 142) | 1.02 (1.02, 157) | 2.0× | True |
| short | 100 figures | 2 | 0.37 (0.68, 151) | 0.65 (1.23, 168) | 1.8× | True |
| short | viewer, whole chr1: first view | 2 | 982 ms | 2045 ms | 2.1× | True |
| short | viewer, whole chr1: MAPQ >= 30 | 2 | 33 ms | 1914 ms | 58.2× | True |
| short | viewer, whole chr1: MAPQ >= 20 | 2 | 33 ms | 1753 ms | 53.2× | True |
| short | viewer, whole chr1: 100 bp windows | 2 | 36 ms | 1763 ms | 49.5× | True |
| short | viewer, whole chr1: against MAPQ >= 30 | 2 | 147 ms | 2093 ms | 14.2× | True |
| long | windows, 1 kb | 1 | 0.78 (0.79, 31) | 1.93 (1.93, 36) | 2.5× | True |
| long | windows, 1 kb | 2 | 0.45 (0.82, 41) | 1.13 (2.10, 43) | 2.5× | True |
| long | windows, 100 bp | 1 | 0.82 (0.82, 38) | 2.12 (2.13, 60) | 2.6× | True |
| long | windows, 100 bp | 2 | 0.55 (0.95, 42) | 1.21 (2.24, 70) | 2.2× | True |
| long | windows, 1 kb, -bq 20 | 1 | 0.98 (0.99, 45) | 3.80 (3.81, 41) | 3.9× | True |
| long | windows, 1 kb, -bq 20 | 2 | 0.71 (1.30, 55) | 2.21 (3.96, 50) | 3.1× | True |
| long | every position | 1 | 1.08 (1.08, 33) | 3.77 (3.77, 51) | 3.5× | True |
| long | every position | 2 | 0.67 (1.24, 42) | 2.03 (3.85, 87) | 3.0× | True |
| long | index | 1 | 0.82 (0.82, 17) | 2.34 (2.33, 74) | 2.8× | True |
| long | index | 2 | 0.46 (0.86, 26) | 1.36 (2.59, 99) | 3.0× | True |
| long | compare q=30,P, tracks | 1 | 2.25 (2.26, 80) | 5.67 (5.68, 114) | 2.5× | True |
| long | compare q=30,P, tracks | 2 | 1.38 (2.65, 118) | 3.49 (6.55, 246) | 2.5× | True |
| long | compare q=30,P, 1 kb | 1 | 1.17 (1.18, 59) | 2.26 (2.27, 53) | 1.9× | True |
| long | compare q=30,P, 1 kb | 2 | 0.65 (1.11, 87) | 1.39 (2.60, 80) | 2.2× | True |
| long | compare bq=20, 1 kb | 1 | 1.59 (1.59, 65) | 10.55 (10.57, 73) | 6.6× | True |
| long | compare bq=20, 1 kb | 2 | 0.97 (1.77, 99) | 6.18 (11.41, 114) | 6.4× | True |
| long | 100 figures | 1 | 1.08 (1.08, 146) | 2.00 (1.99, 159) | 1.8× | True |
| long | 100 figures | 2 | 0.73 (1.36, 154) | 1.30 (2.46, 183) | 1.8× | True |
| long | viewer, whole chrL: first view | 2 | 479 ms | 1131 ms | 2.4× | True |
| long | viewer, whole chrL: MAPQ >= 30 | 2 | 27 ms | 641 ms | 23.8× | True |
| long | viewer, whole chrL: MAPQ >= 20 | 2 | 29 ms | 595 ms | 20.6× | True |
| long | viewer, whole chrL: 100 bp windows | 2 | 28 ms | 568 ms | 20.0× | True |
| long | viewer, whole chrL: against MAPQ >= 30 | 2 | 105 ms | 762 ms | 7.3× | True |
| short, realistic | windows, 1 kb | 1 | 0.92 (0.93, 28) | 1.88 (1.88, 39) | 2.0× | True |
| short, realistic | windows, 1 kb | 2 | 0.56 (1.04, 44) | 1.25 (2.35, 59) | 2.2× | True |
| short, realistic | windows, 100 bp | 1 | 0.83 (0.82, 35) | 2.01 (2.02, 61) | 2.4× | True |
| short, realistic | windows, 100 bp | 2 | 0.53 (0.99, 54) | 1.19 (2.22, 103) | 2.2× | True |
| short, realistic | windows, 1 kb, -bq 20 | 1 | 1.15 (1.15, 39) | 3.30 (3.31, 38) | 2.9× | True |
| short, realistic | windows, 1 kb, -bq 20 | 2 | 0.60 (1.13, 64) | 1.78 (3.40, 58) | 2.9× | True |
| short, realistic | every position | 1 | 1.54 (1.51, 27) | 4.23 (4.18, 55) | 2.7× | True |
| short, realistic | every position | 2 | 0.80 (1.50, 46) | 2.43 (4.73, 123) | 3.0× | True |
| short, realistic | index | 1 | 0.85 (0.84, 16) | 2.65 (2.65, 58) | 3.1× | True |
| short, realistic | index | 2 | 0.57 (1.06, 20) | 1.42 (2.74, 77) | 2.5× | True |
| short, realistic | compare q=30,P, tracks | 1 | 1.38 (1.38, 33) | 2.95 (2.96, 70) | 2.1× | True |
| short, realistic | compare q=30,P, tracks | 2 | 0.89 (1.73, 56) | 1.84 (3.52, 159) | 2.1× | True |
| short, realistic | compare q=30,P, 1 kb | 1 | 1.51 (1.51, 68) | 2.73 (2.74, 87) | 1.8× | True |
| short, realistic | compare q=30,P, 1 kb | 2 | 0.90 (1.65, 84) | 1.53 (2.86, 148) | 1.7× | True |
| short, realistic | compare bq=20, 1 kb | 1 | 2.21 (2.21, 71) | 4.68 (4.68, 89) | 2.1× | True |
| short, realistic | compare bq=20, 1 kb | 2 | 1.13 (2.14, 90) | 2.82 (5.39, 138) | 2.5× | True |
| short, realistic | 100 figures | 1 | 0.36 (0.36, 141) | 0.82 (0.82, 152) | 2.3× | True |
| short, realistic | 100 figures | 2 | 0.26 (0.49, 152) | 0.53 (1.01, 161) | 2.0× | True |
| short, realistic | viewer, whole chr1: first view | 2 | 593 ms | 1384 ms | 2.3× | True |
| short, realistic | viewer, whole chr1: MAPQ >= 30 | 2 | 32 ms | 1088 ms | 34.5× | True |
| short, realistic | viewer, whole chr1: MAPQ >= 20 | 2 | 30 ms | 1293 ms | 42.5× | True |
| short, realistic | viewer, whole chr1: 100 bp windows | 2 | 30 ms | 1280 ms | 42.4× | True |
| short, realistic | viewer, whole chr1: against MAPQ >= 30 | 2 | 184 ms | 1477 ms | 8.0× | True |
| long, realistic | windows, 1 kb | 1 | 0.80 (0.79, 28) | 1.98 (1.99, 35) | 2.5× | True |
| long, realistic | windows, 1 kb | 2 | 0.57 (1.04, 41) | 1.28 (2.38, 43) | 2.2× | True |
| long, realistic | windows, 100 bp | 1 | 0.78 (0.78, 35) | 1.94 (1.93, 61) | 2.5× | True |
| long, realistic | windows, 100 bp | 2 | 0.58 (1.00, 43) | 1.22 (2.25, 75) | 2.1× | True |
| long, realistic | windows, 1 kb, -bq 20 | 1 | 1.18 (1.19, 42) | 3.23 (3.24, 41) | 2.7× | True |
| long, realistic | windows, 1 kb, -bq 20 | 2 | 0.72 (1.29, 54) | 2.35 (4.51, 51) | 3.3× | True |
| long, realistic | every position | 1 | 1.08 (1.09, 29) | 3.55 (3.54, 52) | 3.3× | True |
| long, realistic | every position | 2 | 0.71 (1.33, 44) | 2.20 (4.23, 81) | 3.1× | True |
| long, realistic | index | 1 | 1.01 (1.00, 26) | 2.32 (2.31, 72) | 2.3× | True |
| long, realistic | index | 2 | 0.55 (1.04, 34) | 1.42 (2.67, 105) | 2.6× | True |
| long, realistic | compare q=30,P, tracks | 1 | 2.25 (2.25, 77) | 5.89 (5.90, 117) | 2.6× | True |
| long, realistic | compare q=30,P, tracks | 2 | 1.27 (2.35, 145) | 3.35 (6.33, 233) | 2.6× | True |
| long, realistic | compare q=30,P, 1 kb | 1 | 0.99 (0.98, 56) | 2.30 (2.30, 53) | 2.3× | True |
| long, realistic | compare q=30,P, 1 kb | 2 | 0.71 (1.28, 89) | 1.45 (2.67, 80) | 2.0× | True |
| long, realistic | compare bq=20, 1 kb | 1 | 1.51 (1.49, 66) | 9.81 (9.82, 73) | 6.5× | True |
| long, realistic | compare bq=20, 1 kb | 2 | 1.08 (1.91, 116) | 6.63 (12.32, 116) | 6.1× | True |
| long, realistic | 100 figures | 1 | 0.92 (0.91, 148) | 1.95 (1.95, 152) | 2.1× | True |
| long, realistic | 100 figures | 2 | 0.72 (1.35, 156) | 1.43 (2.74, 172) | 2.0× | True |
| long, realistic | viewer, whole chrL: first view | 2 | 607 ms | 1261 ms | 2.1× | True |
| long, realistic | viewer, whole chrL: MAPQ >= 30 | 2 | 29 ms | 585 ms | 20.5× | True |
| long, realistic | viewer, whole chrL: MAPQ >= 20 | 2 | 27 ms | 568 ms | 21.1× | True |
| long, realistic | viewer, whole chrL: 100 bp windows | 2 | 30 ms | 503 ms | 17.0× | True |
| long, realistic | viewer, whole chrL: against MAPQ >= 30 | 2 | 103 ms | 737 ms | 7.2× | True |

Medians; the builds take turns. Same output = equal text after decompression (viewer: equal results).

