# deptrace fair performance matrix

deptrace 2.1.0, 2 CPU cores, 3 repetitions (median), threads 2

## w1 two policies (window statistics, 1 kb, short reads)

| run | wall s | CPU s | peak RSS MB | blocks (unique) | disk read MB | output bytes |
|---|---|---|---|---|---|---|
| depth A + depth B | 3.31 | 6.31 | 61 | 40652 (40550) | 1214 | 515907 |
| compare A vs B | 2.22 | 4.02 | 125 | 20502 (20275) | 613 | 4085343 |

20000 windows; window sums of A and B identical in both: True.

## w2 first and repeated queries

| workload | page cache | walls s | mean ± SD s |
|---|---|---|---|
| depth_w1k | cold | 1.70, 1.78, 1.83 | 1.77 ± 0.07 |
| depth_w1k | warm | 1.95, 1.83, 1.88 | 1.89 ± 0.06 |
| compare | cold | 2.32, 2.10, 2.24 | 2.22 ± 0.11 |
| compare | warm | 2.00, 1.95, 2.10 | 2.01 ± 0.07 |

Cold: the BAM and its index dropped from the page cache (posix_fadvise DONTNEED) before every run.

## w3 viewer: fixed query sequence (12 shifted 500-kb views)

| block cache | phase | p50 ms | p95 ms | total s | cache hit rate |
|---|---|---|---|---|---|
| off | first | 52 | 61 | 0.64 | 0% |
| off | new_filter | 52 | 60 | 0.63 | 0% |
| off | again | 3 | 4 | 0.04 | 0% |
| 512 MB | first | 27 | 56 | 0.35 | 70% |
| 512 MB | new_filter | 13 | 15 | 0.16 | 100% |
| 512 MB | again | 3 | 3 | 0.03 | 0% |

Phases: first = 12 views stepping 125 kb (each overlaps the previous by 375 kb); new_filter = the same views with MAPQ ≥ 1 (blocks reused, results recomputed); again = the first views once more (served by the result cache).
Cancelled whole-chromosome job, block cache off: RSS 14 → 40 MB while running → 14 MB after cancel and GC (block cache holding 0 of 0 MB); running jobs after cancel 0; goroutines 4 → 4.
Cancelled whole-chromosome job, block cache 512 MB: RSS 134 → 483 MB while running → 528 MB after cancel and GC (block cache holding 511 of 512 MB); running jobs after cancel 0; goroutines 4 → 4.

## w4 batch figures (100 regions, SVG + per-base text)

| block cache | wall s | CPU s | peak RSS MB | bytes written | data digest |
|---|---|---|---|---|---|
| off | 0.67 | 1.24 | 40 | 57757860 | ab880a0698fe714b |
| 64 MB | 0.57 | 1.08 | 169 | 57757860 | ab880a0698fe714b |
| 256 MB | 0.65 | 1.24 | 393 | 57757860 | ab880a0698fe714b |

Figure data identical across cache settings: True.

## w5 per-base output (every position of chr1, BGZF)

| build | zlevel | wall s | CPU s | peak RSS MB | bytes | text digest |
|---|---|---|---|---|---|---|
| this | default | 2.72 | 5.17 | 96 | 66169185 | 7a75ab496dc0193d |
| this | 1 | 2.93 | 5.53 | 91 | 66169185 | 7a75ab496dc0193d |
| this | 5 | 5.00 | 9.61 | 128 | 49152907 | 7a75ab496dc0193d |
| v2.0.0 | default | 2.94 | 5.63 | 87 | 66169185 | 7a75ab496dc0193d |
| v2.0.0 | 1 | 2.74 | 5.20 | 89 | 66169185 | 7a75ab496dc0193d |
| v2.0.0 | 5 | 5.32 | 10.26 | 126 | 49152907 | 7a75ab496dc0193d |
| v1.7.0 | default | 4.83 | 9.31 | 124 | 49152907 | 7a75ab496dc0193d |

## w6 threads and decode-once

| workload | threads | wall s | speedup | CPU s | peak RSS MB | blocks | unique | repeated |
|---|---|---|---|---|---|---|---|---|
| short_w1k | 1 | 2.83 | 1.00 | 2.84 | 40 | 20326 | 20275 | 51 |
| short_w1k | 2 | 1.56 | 1.82 | 2.98 | 60 | 20326 | 20275 | 51 |
| short_w1k | 4 | 1.67 | 1.70 | 3.22 | 76 | 20414 | 20275 | 139 |
| long_w1k | 1 | 2.02 | 1.00 | 2.01 | 37 | 8454 | 8288 | 166 |
| long_w1k | 2 | 1.19 | 1.69 | 2.22 | 44 | 8936 | 8288 | 648 |
| long_w1k | 4 | 1.12 | 1.80 | 2.12 | 64 | 9362 | 8288 | 1074 |
| bed_dispersed | 1 | 3.00 | 1.00 | 2.99 | 52 | 20294 | 20274 | 20 |
| bed_dispersed | 2 | 1.73 | 1.74 | 3.25 | 77 | 20294 | 20274 | 20 |
| bed_dispersed | 4 | 1.74 | 1.72 | 3.34 | 85 | 20418 | 20274 | 144 |
| bed_overlapping | 1 | 0.34 | 1.00 | 0.33 | 21 | 2074 | 2038 | 36 |
| bed_overlapping | 2 | 0.20 | 1.71 | 0.35 | 26 | 2114 | 2038 | 76 |
| bed_overlapping | 4 | 0.19 | 1.79 | 0.34 | 41 | 2192 | 2038 | 154 |
| long_compare | 1 | 2.61 | 1.00 | 2.60 | 54 | 9427 | 8288 | 1139 |
| long_compare | 2 | 1.44 | 1.81 | 2.68 | 82 | 9427 | 8288 | 1139 |
| long_compare | 4 | 1.35 | 1.93 | 2.49 | 124 | 9362 | 8288 | 1074 |

blocks = BGZF blocks decompressed (repeats included); unique = distinct blocks; repeated = decompressed again (task boundaries, overlapping regions not served by the cache).

