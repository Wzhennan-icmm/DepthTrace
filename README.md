# DepthTrace

**English** · [简体中文](README.zh-CN.md) · [Changelog (Chinese)](CHANGELOG.md) · [Roadmap (Chinese)](docs/roadmap.zh-CN.md) · [MIT licence](LICENSE)

**Plot sequencing depth from BAM files and trace differences back to individual alignments.**
Which positions fall below 10× when you change a filter? DepthTrace compares two counting policies
on the same BAM, identifies the records that change the counts and exports evidence and a replay manifest.

Use the browser viewer to explore per-base or binned depth across samples. Use the command line to
generate SVG and PDF plots in batches and write statistics in PanDepth format. The standalone executable
runs without Python, samtools or htslib.

![DepthTrace plot of simulated sequencing depth with three low-coverage regions across 120 kb](docs/plot-example.en.svg)

In this simulated example, filtering out reads with MAPQ below 30 reduces depth at two copies of a repeated segment
(30–36 kb and 80–86 kb). The gap at 60–62 kb comes from a simulated deletion. The plot uses 250 bp windows.

## Quick start from source

Use Go 1.24 or later. Run these commands in the source directory containing `go.mod` on macOS or Linux.

```sh
go build -o depthtrace .
./depthtrace version
./depthtrace help en
./depthtrace gui
```

On Windows, run `go build -o depthtrace.exe .` and then `.\depthtrace.exe gui` in PowerShell.
The remaining examples assume that `depthtrace` is on your `PATH`. Use `./depthtrace` to run the local build.

With Python 3 and NumPy installed, you can replay the [simulated example](examples/README.md)
and reproduce the figure above.

```sh
DEPTHTRACE="$PWD/depthtrace" sh examples/run_example.sh
./depthtrace plot -lang en -i examples/demo/scenario.bam -R chrS:1-120000 \
  -q 30 -P -s -w 250 -style area -width 1040 -height 195 \
  -names 'Simulated reads' -o scenario.svg
```

## Migrating from deptrace to DepthTrace

Version 2.2.1 changes the name and preserves the algorithms and counting rules of 2.2.0.
The program was called `bamdepth` through 2.0, then `deptrace` in 2.1.0 and 2.2.0.

- Update calls to this program from `deptrace` to `depthtrace`. Subcommands and flags stay the same.
  The macOS application is `DepthTrace.app`.
- Use the `DEPTHTRACE_` prefix, for example `DEPTHTRACE_LANG=en` or `DEPTHTRACE_NOASM=1`.
  If a new variable is unset, the program falls back to its `DEPTRACE_*` counterpart.
- The format identifiers remain `deptrace-policy/1`, `deptrace-counting/3` and `deptrace-manifest/2`.
  Comparison tracks and evidence files keep their original headers, including any legacy names,
  so historical digests can still be checked. Leave archived records and manifests unchanged.
  To recompute a previous comparison, run `depthtrace replay -manifest review/manifest.json`.
- Screenshots and sample figures in the Chinese guide show earlier versions and may use a previous name.
  The performance and validation records below describe 2.2.0 and earlier releases.

## Historical benchmarks for 2.2.0 and 2.1.0

Against 2.1.0 on the same 2-core x86-64 VM, builds taking turns, every output checked to be equal (four
simulated data sets, 1 and 2 threads, medians of 3):

| Work | Faster than 2.1.0 |
|---|---|
| Window statistics (`depth -w`) | 1.7–2.6× |
| Window statistics, base quality ≥ 20 (`-bq 20`) | 2.7–3.9× |
| Per-base depth (`depth -a`) | 2.6–3.5×, files about 40% smaller, about half the memory |
| `index` | 2.2–3.1× |
| `compare` | 1.7–2.6×; 2.1–6.6× when the policies differ in base quality |
| 100 figures (`plot`) | 1.8–2.3× |
| Viewer, first view of a whole chromosome | 2.1–2.4× |
| Viewer, then another MAPQ, flag filter or window size | 17–58× (about 30 ms for a 10–20 Mb chromosome); policy comparison 7–14× |

Counting contract, commands and options are unchanged, and manifests of 2.1 replay as they are.

Version 2.1 followed an external review: one verification standard for the viewer and the command line
(`replay`, `verify`, result bundles), content identity of inputs (`-identity`, `record_key`), a defined
interaction of mate overlaps and filters (`mate_transfer`; positive and negative contributions reported
separately), base quality (`-bq`), sensitivity to undeterminable reads (`compare -sensitivity`), cross-tool
recipes (`depthtrace recipe`), English help and a reproducible example. See [CHANGELOG](CHANGELOG.md) (Chinese).

## Run a packaged build

The following filenames refer to local 2.2.1 builds. See the packaging commands below.

| System | File | How to run |
|---|---|---|
| macOS 11+ (Apple silicon and Intel) | `depthtrace-v2.2.1-macOS.zip` | Unzip, drag `DepthTrace.app` to Applications and open it. |
| Linux x86_64 / ARM64 | `depthtrace-v2.2.1-linux.tar.gz` | Extract and run `sh install.sh` to add the menu entry and `~/.local/bin/depthtrace`, or run the binary directly. |
| Windows 10/11 x86_64 | `depthtrace-windows-amd64.exe` | Double-click the executable. |

`depthtrace gui -r ref.fa -g genes.gff3 a.bam b.bam` opens files directly. For remote access, run
`depthtrace gui -t 16 /data/sample.bam` on the server. If it prints port 8765, run
`ssh -L 8765:127.0.0.1:8765 user@server` locally and open the printed link. If the port differs,
replace both occurrences of 8765. Keep the access token in the link private. Use `-t` to limit threads for `depth`, `plot`, `index`, `gui`,
`compare`, `evidence` and `replay`. The default uses all CPU cores.

## Command line

```bash
depthtrace depth -i in.bam -o out                 # per-chromosome statistics (= pandepth -i in.bam -o out)
depthtrace depth -i in.bam -o out -w 1000         # 1-kb windows; -step for sliding windows (bedtools makewindows)
depthtrace depth -i in.bam -o out -b exome.bed    # BED regions;  -g genes.gff3 for genes (PanDepth -g)
depthtrace depth -i in.bam -o out -a -R chr1:1-5000000   # every position (zeros included)
depthtrace depth -i ont.bam -o out -w 10000 -P -q 20 -minid 90 -minlen 1000   # long reads: primary, MAPQ, identity, length
depthtrace depth -i in.bam -o out -w 1000 -bq 20  # bases with quality >= 20 only
depthtrace plot -i normal.bam -i tumor.bam -R chr17:7,560,000-7,600,000 -g genes.gff3 -o fig.svg
depthtrace index -t 8 in.bam
```

Output columns as PanDepth (`Start` 1-based, `MeanDepth = TotalDepth / Length`):
`#Chr Length CoveredSite TotalDepth Coverage(%) MeanDepth` (chr.stat), with `Start End` (win.stat),
`Start End RegionID` (bed.stat), `Start End GeneID` (gene.stat). Filters shared by `depth`, `plot`, `policy`
and the viewer: `-q` MAPQ, `-x` exclude flags (any bit, default 1796), `-incl` required flags (all bits),
`-J` count CIGAR D, `-s` count mate overlaps once, `-u` unique alignments, `-P` primary only, `-minid`,
`-minlen`, `-bq`, and `-mapq255` / `-noid` / `-noqual` (`keep`|`drop`) for undeterminable reads.
`depthtrace <command> -h` lists every option; set `DEPTHTRACE_LANG=en` for English help.

## Comparing two counting policies

```bash
depthtrace compare -i in.bam -b targets.bed -A default -B q=30,P -T 10,20 -o summary/
depthtrace policy -q 20 -P -minid 90 -bq 10 -name strict -o strict.json      # a policy as versioned JSON
depthtrace compare -i in.bam -b targets.bed -A default -B q=30,P -evidence -identity file -o review/
depthtrace compare -i in.bam -b targets.bed -A "q=20,minid=0.95" -sensitivity -o sens/
depthtrace evidence -manifest review/manifest.json -R chr1:1,200,001-1,210,000 -o ev.tsv
depthtrace replay -manifest review/manifest.json        # recompute and check
depthtrace verify -manifest review/manifest.json        # check the files only
depthtrace recipe -A q=30,P,s -i in.bam -R chr1:1-1000000   # samtools depth / mosdepth / PanDepth equivalents
```

Inline policies: `q=30`, `x=3844`, `incl=1`, `u`, `P`, `J`, `s`, `minid=0.95`, `minlen=1000`, `bq=20`,
`mapq255=drop`, `noid=drop`, `noqual=drop`, `name=…`; `default` is the default policy. Unwritten fields take
their defaults, never the other policy's values.

**How the difference is decomposed.** For every base, Δ(x) = D_A(x) − D_B(x). A record's *contribution*
c_P under policy P is the set of reference positions it adds to D_P: empty if the record is not eligible
under P; otherwise its counted blocks (M/=/X bases with quality ≥ the threshold, plus CIGAR D when P counts
deletions) minus the overlap subtracted when P counts mate overlaps once. Every record whose contribution
differs inside the compared regions is in exactly one class, decided in a fixed order:

1. **A_only** — eligible under A, not B; keyed by the exclusive combination of B's failing conditions
   (`mapq`, `supplementary+mapq`, …), so no record is counted under two reasons.
2. **B_only** — the reverse, keyed by A's conditions.
3. **counting** — counted by both at different positions. Each differing position has one cause: where the
   record's own counted blocks differ, `count_deletions` (a CIGAR D position) or `base_quality` (an M/=/X
   base above one threshold only); elsewhere the subtracted mate overlap differs: `mate_overlap` when only
   one policy counts overlaps once, `mate_transfer` when both do but the overlap moved (the other mate is
   eligible, or counts that position, under one policy only). A record with several causes is keyed by the
   combination, e.g. `count_deletions+mate_transfer`.

Example (the reviewer's minimal case): a fully overlapping pair, read 1 first in the file. Under A, read 1
counts and read 2's overlap is subtracted; B excludes read 1 (MAPQ), so read 2 keeps those bases. Reported:
read 1 `A_only` +100, read 2 `counting` `mate_transfer` −100, net 0 — both changes visible.

Each row reports `plus` = |c_A ∖ c_B| (positions counted under A only), `minus` = |c_B ∖ c_A| and the net
(plus − minus). Per interval, `delta_sum = A_only_bases − B_only_bases + counting_bases`, and
`counting_bases` is the sum of the four per-cause columns. Medians, P10 and P90 are nearest-rank quantiles of
D_A and D_B computed independently.

| Output | Content |
|---|---|
| `intervals.tsv` | per interval: A/B sums and means, Δ sum and mean, `A_only_bases`, `B_only_bases`, `counting_bases`, `counting_{deletion,quality,overlap,transfer}_bases`, coverage ≥1×, median, P10, P90, max, `lost_T` (A≥T, B<T) and `gained_T` (B≥T, A<T) for every threshold |
| `reasons.tsv` | per interval and key: class, reasons, records, bases, plus, minus; `A_only_any`/`B_only_any` rows total single conditions (records overlap, not additive), `counting_any` rows total single causes (bases additive) |
| `depth_*.bedGraph` | per-base A, B, delta, A_only, B_only (and counting), compared regions only, 0-based half-open |
| `evidence.tsv` | every record whose contribution differs inside the regions: sample, read group, name, read end, `record_id` (BGZF virtual offset), `record_key` (first 16 hex digits of SHA-256 over the 11 mandatory SAM fields), position, flag, MAPQ, CIGAR, aligned bases, identity and its source, HP/PS/SA, status under A and B, class, reasons, undeterminable attributes, bases under A and B, delta, plus, minus, `mate_record`, and the counted segments under A and B |
| `manifest.json` | `deptrace-manifest/2`: tool and counting-contract versions, command, input identity, @SQ names/lengths/M5 digest, both complete policies, regions, parameters, definitions, undeterminable counts, the SHA-256 of the uncompressed text of every output (evidence also without `record_id`/`mate_record`), summary, and presentation (compression, threads, viewer view) kept apart |

**Replay report.** *Input identity*: content digests when the manifest has them (a recompressed BAM is
reported as "records identical, file bytes differ"); otherwise size, mtime, header and index, and a changed
mtime that cannot be resolved is reported as *not verified*. *Numeric results*: every output digest; evidence
that differs only in `record_id` is reported equal, with a note. *Presentation*: reported, never part of the
verdict. Exit status 0 = identity verified and all digests equal; 1 = numeric results differ; 3 = numbers
equal but identity not verified, or a pre-2.1 viewer manifest that holds only the total difference.

**Sensitivity.** `-sensitivity` sets policy B = policy A with every undeterminable read dropped (MAPQ 255
under a MAPQ threshold, unknown identity under `-minid`, missing qualities under `-bq`). Dropping reads never
raises any depth (overlaps only move), which is checked; `lost_T` counts the bases whose coverage call
depends on such reads.

**Cross-tool recipes.** `depthtrace recipe` maps a policy onto samtools depth 1.25, mosdepth 0.3.11 and
PanDepth 2.26 options (from their documentation), marks each rule as matched (✓), approximate (≈) or
inexpressible (✗), and prints runnable commands. `bench/crosscheck.py` runs them and compares with
`depthtrace depth -a` position by position (positions, identical fraction, largest difference, first
differing positions), recording tool versions and commands. These tools were not available on the
development machine, so no cross-tool numbers are claimed here.

## Counting contract `deptrace-counting/3`

- Default as samtools depth (1.13+) and PanDepth: exclude flags 1796; MAPQ ≥ 0; count CIGAR M/=/X; D only
  with `-J`; N, I, S, H, P never. CIGARs with more than 65,535 operations (CG tag), BAI and CSI indexes.
- Base quality (`-bq`): M/=/X bases below the threshold are not counted; D has no base and is unaffected.
- Thresholds are inclusive (MAPQ, identity, base quality, aligned length); exclude flags match any bit,
  required flags all bits. Identity = matches / (matches + mismatches + indel events), from NM, else =/X,
  else 1 − de; NM and =/X give exact ratios compared exactly, `de` (a 32-bit float) is compared with a 1e-6
  tolerance (`de:f:0.05` passes `-minid 0.95`).
- Each record is counted, excluded (all failing conditions recorded) or undeterminable: MAPQ 255 under a
  MAPQ threshold, unknown identity under `-minid`, missing qualities under `-bq`. The rule (`keep`/`drop`) is
  explicit, and such reads are counted — kept or dropped — whenever every other condition passes.
- Mate overlaps (`-s`): mates pair by name (and read group when there are several), must be read 1 and read 2
  on the same reference with positions pointing at each other, primary records only. The overlap is counted
  once and kept by the mate met first in the file (smaller start; for equal starts the earlier record); it
  is subtracted from the later mate only where the first mate is eligible and counts the base. Results do
  not depend on how the work is split into parallel tasks (tested across task boundaries).
- `NA` marks a reference sequence missing from a BAM header; 0 is a covered-nothing position. Quantiles are
  exact above 65,535×. Coordinates: BED, bedGraph and compare TSV 0-based half-open; `-R` and PanDepth `Start`
  1-based. Reference bases are never read for depth (FASTA only for GC content).

## Why it is fast

- **Four blocks at once in one thread.** Each DEFLATE symbol must be decoded before the next one can be found,
  so a CPU mostly waits when it decodes one block. BGZF blocks are independent: every thread interleaves the
  decoding of four of them in one loop with hardly any data-dependent branch (AVX2/BMI2 assembly on x86-64;
  the same algorithm in portable Go elsewhere). Every CRC-32 is checked.
- **Difference array** for depth (two updates per alignment block and one running sum), with vector loops for
  sums, window statistics and threshold counts; **bit sets of positions** for base-quality rules.
- **Outputs are formatted and compressed by the workers.** Per-base depth and the tracks of `compare` have an
  encoder that knows how a line follows from the one before; it needs no search for matches, and its files are
  smaller than those of the general level 9 (per-base depth by 24%, tracks by 10–20% in total).
- **Summary tiles in the viewer**: about 8 bytes per alignment of the regions seen. Panning, zooming, other
  filters, window sizes and policy comparisons no longer read the BAM (base-quality filters do; the first use of
  identity, aligned length, unique alignments or mate overlaps reads it once more).
  `gui -cache` sets the memory (default 512 MB: 3/4 for tiles, 1/4 for decompressed blocks).
- One pass over the BAM for several outputs, and for both policies of `compare`.

## Performance measurements for 2.2.0

Measured with `bench/fair_matrix.py` on the 2-core development VM (x86-64, 2.3 GHz, AVX-512; median of 3, about
±15% between repetitions; full results, also against 2.1.0, in `bench/results/fair_matrix_2.2.0.md`). Below:
simulated short reads (`testdata/bigbench_gen.py`, 20 Mb, 30×, 150 bp, BAM 602 MB), 2 threads, unless noted.

| Workload | Result |
|---|---|
| Windows of 1 kb, 2.1.0 → 2.2.0 | 1.49 → 0.82 s; realistic qualities (233 MB) 1.25 → 0.56 s; long reads (397 MB) 1.13 → 0.45 s |
| Two policies, 1-kb windows: `depth` run twice vs one `compare` | 1.75 s, CPU 3.28 s, 43 MB, 40,684 blocks vs 1.22 s, CPU 2.28 s, 87 MB, 21,415 blocks; all 20,000 window sums identical |
| Cold vs warm page cache (`depth`; `compare`) | 1.14 vs 0.93 s; 1.53 vs 1.22 s (the host keeps its own cache; from a real disk, the disk is now the bottleneck) |
| Viewer, 12 views stepping 125 kb | `-cache 0` p50 31 ms / p95 42 ms; 512 MB p50 17 ms / p95 50 ms; same views, new filter: 33 vs 8 ms |
| Cancelled whole-chromosome job | memory returns to baseline with `-cache 0`; otherwise 27 MB of summary tiles are kept |
| 100 figures | cache off 0.37 s / 31 MB, 64 MB 0.29 s / 146 MB, 256 MB 0.39 s / 308 MB; identical outputs |
| Per-base output, 20 M lines | 1.0–1.3 s, 37.5 MB at every `-zlevel`; 2.1.0: 3.1 s / 66 MB (level 1), 5.7 s / 49 MB (level 5) |
| Threads 1 → 2 | 1.5–1.8× for short, long, dispersed BED, overlapping BED and long-read compare |
| Decode once | short reads: 0.3% of blocks decompressed twice; long reads: 7.9% (compare 13%) at task boundaries |

The gain comes from using execution units of a core that were idle before, so it is smaller while the other
hyper-thread of the same core is busy too. No other tool was measured on the same machine.

## Validation record for 2.2.0

**2.2.0 against 2.1.0:** 869 commands (`depth`, `plot`, `compare` with all kinds of filters, policies, windows,
formats and thread counts, on seven small and two large files) give the same output byte for byte after
decompression, with the assembly loops and with the portable code; indexes built are the same; viewer results
are equal; manifests written by 2.1.0 replay with 2.2. All tests below pass as well. New unit tests compare
the decompressor with the standard library (also on damaged data, and against inaccessible memory pages), the
vector loops with plain ones, the output encoders with their input, summary tiles with the BAM, and the
bit-set path of `compare` with the lists of blocks, on random BAMs and policies.

All test data are simulated. `testdata/simbam.py` is an independent Python BAM/BAI/CSI writer, simulator and
NumPy oracle (no code shared with the Go implementation). `run_tests.py`, `test_api.py`, `test_annot.py`,
`test_plot.py` check the depth engine, viewer data, gene statistics and figures; `test_compare.py` checks
every track, interval statistic, reason row (records, bases, plus, minus) and evidence column (including
`record_key` recomputed from the BAM bytes in Python) for 15 policy pairs; `test_semantics.py` holds
hand-written expectations (the reviewer's transfer case, D inside an overlap, base quality, thresholds,
`de` rounding, mates across task boundaries, inconsistent mate information, sensitivity); `test_replay.py`
covers replay verdicts, recompression, tampered bundles and the [+1, −1] vs [0, 0] case;
`test_gui_compare.py` drives the viewer with Playwright. Nine deliberate mutations of the new logic are each
caught.

To run the comparison and counting tests with Python 3 and NumPy, use the local build from the quick start.

```sh
python3 testdata/simbam.py /tmp/sim
python3 testdata/test_compare.py ./depthtrace /tmp/sim
python3 testdata/test_semantics.py ./depthtrace
```

The plot tests also use `qpdf`. The browser tests require Playwright and Chrome or Chromium.
The [worked example](examples/README.md) regenerates a simulated scenario from a fixed seed and
replays the included manifest to check the output digests.

## Limitations

- BAM only (convert CRAM/SAM first); coordinate-sorted input.
- No real-data validation matrix (HG002/GIAB) or cross-tool position-by-position comparison has been run on
  the development machine; scripts are provided. Multi-policy robustness intervals (D_min/D_max), comparisons
  between different BAMs or reference builds, and persisted tracks are not implemented. HP/PS tags are only
  listed in evidence.
- Messages printed while running are Chinese; help is available in English.
- Performance was measured on one 2-core x86-64 VM with simulated data only. **Speed on Apple silicon and ARM
  servers has not been measured**: they run the portable code, which on x86-64, with assembly switched off, is
  1.3–2.2× faster than 2.1.0.
- `DEPTHTRACE_NOASM=1` switches the assembly loops off; results must not change.
- macOS and Windows builds were compiled and checked, not run on real machines; the macOS app is unsigned.

## Build from source and package

The executable requires Go 1.24 or later and no third-party Go modules. Run the following commands
from the source root. Icon generation uses Python 3 and Pillow. The macOS packager also needs Python 3.

```sh
go build -o depthtrace .                                     # current platform
sh build.sh                                                  # cross-compile into dist/
python3 packaging/make_icons.py packaging/icons               # generate icons
python3 packaging/build_macos_app.py dist 2.2.1 packaging/icons  # package DepthTrace.app
sh packaging/build_linux_pkg.sh 2.2.1                         # package Linux binaries
```

## Licence

MIT — see [LICENSE](LICENSE).
