# DepthTrace

**English** · [简体中文](README.zh-CN.md) · [Worked example](examples/README.md) · [Changelog](CHANGELOG.md) · [MIT licence](LICENSE)

**Measure sequencing depth in BAM and CRAM files and trace changes to individual reads.**

DepthTrace compares counting rules on the same alignments. It shows which positions cross a coverage threshold, which reads changed the count and how filters contributed. It also finds targets with recurrent low coverage across a cohort. The command line and browser viewer share one engine. Files stay on your computer.

![Simulated sequencing depth with two counting rules, read contributions, threshold changes and gene annotations](docs/compare-example.en.svg)

In this [simulated example](examples/README.md), 6,262 bases fall below 20× after filtering and 3,229 remain below 20× under both rules. The curves use 50 bp bins. Threshold counts use individual bases.

> [!IMPORTANT]
> **v2.6.0 regional queries** — A damaged or mismatched BAM index can undercount reads crossing the start of a region. Check the index with `depthtrace index -check in.bam` before analysis. [See the workaround](#indexes-are-compared-with-the-data).

| Task | Command |
|---|---|
| Depth and coverage of genome, windows, BED regions, genes, single bases | `depthtrace depth` |
| Look at depth in a browser, zoom, change filters | `depthtrace` |
| Figures from the command line (SVG / PDF) | `depthtrace plot` |
| Compare two counting rules: where, why, which reads | `depthtrace compare`, then `intervals`, `figure`, `evidence` |
| Does a low-coverage call depend on a parameter? | `depthtrace scan` |
| Recurrently low targets and outlying samples of a cohort | `depthtrace cohort` |
| The same reads aligned by two workflows | `depthtrace bamdiff` |
| Recompute and check a result | `depthtrace replay`, `verify` |
| Does an index file fit its data file? | `depthtrace index -check` |
| Does the program compute correctly on my computer? | `depthtrace selftest` |

Every command has `-h`; set `DEPTHTRACE_LANG=en` for English.

## Installation

Build from the repository root with Go 1.24 or later. On macOS and Linux, run

```sh
go build -o depthtrace .
./depthtrace version
./depthtrace selftest
DEPTHTRACE="$PWD/depthtrace" sh examples/run_example.sh
```

On Windows, use `go build -o depthtrace.exe .` and `.\depthtrace.exe selftest` in PowerShell.
The example uses Python 3. The executable itself has no external runtime dependencies.

### Using a prebuilt package

If you already have a platform package, install it as described below and run `depthtrace selftest`.

- **Linux** (x86-64, ARM64; no root): `tar xzf depthtrace-v2.6.0-linux.tar.gz && sh depthtrace-v2.6.0-linux/install.sh`
- **macOS** (11 or later, Intel and Apple silicon): unpack, open Terminal, type `sh `, drag `install.sh` into the window, press Return.
  The app is not signed with an Apple Developer ID; macOS stops such programs when they were downloaded with a browser (`killed`). The script
  removes the quarantine mark from this app only.
- **Windows** (10 or later, x86-64): run `depthtrace-v2.6.0-windows-amd64.exe`. It is not code-signed: in the SmartScreen dialog choose “More info → Run anyway”.

On a server: `depthtrace gui a.bam` there, `ssh -L 8765:127.0.0.1:8765 user@server` here, then open the printed link (it contains an access token).

## Depth

```bash
depthtrace depth -i in.bam -o out                        # per chromosome
depthtrace depth -i in.bam -w 1000 -o out                # 1-kb windows (-step for sliding windows)
depthtrace depth -i in.bam -b targets.bed -o out         # BED regions
depthtrace depth -i in.bam -g genes.gff3 -o out          # genes (CDS by default)
depthtrace depth -i in.bam -a -o out                     # every base, zeros included (-S: covered bases only)
```

A missing index is built first; `depthtrace index in.bam` does only that (`.bai`, `.csi` for chromosomes beyond 512 Mb, `.crai` for CRAM).

### Indexes are compared with the data

An index that lacks some lines, belongs to another file or has one wrong number still looks fine, but queries end up elsewhere and the reads that they are about vanish from the result. So
the index only helps to find a place; the data file decides whether it is the right one:

1. **When the file is opened:** do the parts listed in the index join up to the whole file, and do its numbers, positions and offsets agree with each other? For CRAM the slice headers are compared as well.
2. **While it is read:** the file is sorted, so the records themselves show whether any were skipped. Every stretch is read from a record in front of it to one behind it without a gap, the next stretch goes on at
   the record where the last one stopped, and a read that reaches into the next stretch has to be in the part of the index for that one too. **For a sequence from its beginning, and for a whole file, no
   read can be missing**, and nothing is read twice. For a region, all reads that begin in it are covered in the same way, and the records right in front of it are compared as well.
3. **On request:** `-check-index full` compares the index with every record first (the file is read once more). `depthtrace index -check in.bam` does only that; its exit status is 1 if an index does not fit.

If something does not fit, the program (and the viewer) says where, makes an index from the data and starts again: the results are those of a correct index. The new index is kept in memory only; the index file stays as it is and no
other is written beside it. `depthtrace index in.bam` renews it, together with an index of the other format (`.csi`, `.bai`) beside it that does not fit either. The manifest records under `index_use` which index was used,
how far it was compared, whether it was made anew, and which index files were rejected and why.

**Known limitation in 2.6.0.** If a BAI or CSI index is damaged or belongs to a different BAM, a regional query can silently miss alignments that begin before the requested interval and extend into it. This can affect ordinary short reads as well as long or spliced reads. In a synthetic test, 50 positions were reported at 19× instead of 20×.

Run `depthtrace index -check in.bam` to check the index without writing files. If it fails, verify the input, rebuild the index on a working copy, check it again and repeat affected analyses. Alternatively, pass `-check-index full` on **each** command that reads the alignments. A check performed by `compare` is not inherited automatically by `figure`, `intervals`, `evidence` or `replay`. An in-memory rebuild leaves the on-disk index unchanged.

An index that lacks only unplaced reads is used as it is, because results do not depend on them.

Filters: `-q` MAPQ, `-bq` base quality, `-x` excluded flags (1796 by default), `-u` uniquely aligned reads, `-P` primary alignments, `-minid`, `-minlen`,
`-s` overlap of mates once (`-s=first`: by the definition of `samtools depth -s`), `-J` count deletions, `-t` threads (results do not depend on it; default: every core the process may use).

### CRAM

Every command and the viewer read CRAM 2.1, 3.0 and 3.1 directly (all compression methods of 3.1 included) and give the same results as for the same records in a BAM file.

**Most rules do not need the reference.** Depth depends on positions, CIGAR, flags, MAPQ, base qualities and tags, which are read without restoring the bases. The reference is needed
by what looks at the sequence: `-minid` (CRAM files usually leave NM out; it is computed from the reference), evidence, and record digests (`-identity records`). Name it with `-r`:

```bash
depthtrace depth   -i in.cram -w 1000 -q 20 -o out                      # no reference needed
depthtrace depth   -i in.cram -minid 98 -r GRCh38.fa -o out
depthtrace compare -i in.cram -b targets.bed -A default -B q=30,P,s -T 20 -evidence -r GRCh38.fa -o cmp
```

- The reference is checked: the stretch used by every slice against the MD5 in the file, or the whole sequence against M5 of the header where slices have none. Another name, length or MD5 is an error.
- Without `-r` the local file named by `UR` in the header and the local cache of samtools (`REF_CACHE`, directories in `REF_PATH`) are tried. Nothing is downloaded.
- The FASTA file may be plain or compressed with `bgzip`.
- Reads without an NM tag in a BAM file have one when they come out of a CRAM file, computed from the reference (as with samtools), so `-minid` can judge them.

## Two rules

```bash
depthtrace compare -i in.bam -b targets.bed -A default -B q=30,P,s -T 20 -g genes.gff3 -evidence -fig svg -o cmp
depthtrace intervals -manifest cmp/manifest.json -state below -G BRCA1,TP53 -g genes.gff3 -o low.bed -evidence low.tsv
depthtrace figure    -manifest cmp/manifest.json -R chr17:43.04M-43.13M -g genes.gff3 -o fig.pdf
```

`compare` writes `intervals.tsv` (sums, difference, contributions, bases reaching the threshold), `totals.tsv` (by row and by union: the intervals [0,100) and
[50,150) have the total lengths 200 and 150), `threshold_20.bed` (contiguous runs of `newly_below` and `newly_above` with genes
and reasons; up to 1 Mb in total, or with `-flips all`, also `always_low` and `always_sufficient`), `reasons.tsv`, `evidence.tsv` (every record that counts differently), per-base tracks, figures and `manifest.json`.

![Viewer showing the two depth tracks, their difference and threshold intervals](docs/viewer.png)

The worked example covers chrS:22,001–70,000 (48,000 bp in 960 bins of 50 bp). Run `examples/run_example.sh` to generate the data and the static comparison figure.

`-A rule -sensitivity` derives rule B by dropping the reads that cannot be judged (MAPQ 255, no NM tag, no base qualities) and checks B ≤ A at every
position. `depthtrace recipe -A rule` writes the closest samtools, mosdepth and PanDepth commands, names every condition they cannot express, and gives the DepthTrace options whose results
equal those of the samtools command.

## Many rules, many samples, two files

```bash
depthtrace scan -i in.bam -b targets.bed -T 20 -P default -P strict:q=30,P,s -vary q=10,20,30 -vary bq=13,20 -vary s -o scan
depthtrace cohort -l samples.tsv -b targets.bed -T 20 -F 0.95 -o cohort        # samples.tsv: path, name, batch
depthtrace bamdiff -1 bwa.bam -2 other.bam -R chr6:31M-33M -T 20 -o diff
```

- `scan` counts under all rules in one pass and splits the bases into those that reach T under every rule, under none, and those whose call **depends on the rule**.
- `cohort` ranks recurrently low targets and outlying samples and writes matrices and an interactive page. A target whose reference sequence a sample lacks is `NA` and
  left out of the denominator.
- `bamdiff` matches the records of two alignments of the same reads and puts every record that counts differently into one class (moved, other CIGAR, other
  filter result, other mate state, extra alignment, in one file only, ambiguous); the classes add up to the depth difference. References must agree in length and M5.

![Rule scan](docs/scan.png)
![Cohort page](docs/cohort.png)

## Figures

`depthtrace plot -i a.bam -i b.bam -R chr17:7.56M-7.6M -g genes.gff3 -r ref.fa -c -o fig.svg` draws depth, GC content and genes of one or more files; `-style` offers 8 styles.

- For a paper: `-letters` marks the panels a, b, c; with `-width 720` the text is about 7–8 pt on a page 180 mm wide; `-lang en`; `-title` replaces the line below the figure. PDF or SVG.
- Every panel of an SVG file is a named group (`<g id="depth-1">`) whose `data-x` and `data-y` give the pixels and the values at both ends of its axes, so that a program can read the depth back
  from the curve. The tests compare figures with the per-base depth in this way.

![Figure from the command line](docs/plot_example.png)

## Recompute and check

`depthtrace replay -manifest m.json` recomputes and reports the **record content**, the **file bytes** and the **results** separately (exit status 0: content verified, results equal;
1: results differ; 3: results equal, content not verified). `depthtrace verify` checks existing result files without recomputing. Manifests of versions 2.0 to 2.2 work.

## Counting rules (contract `deptrace-counting/3`)

1. Counted: CIGAR `M`, `=`, `X`; `D` only with `-J`; never `N`, `I`, `S`, `H`, `P`.
2. Excluded: unmapped reads and reads with any `-x` flag (1796 by default); supplementary alignments count by default.
3. MAPQ 255 means “not available”: kept and reported when a threshold applies, `-mapq255 drop` removes it. `-u` includes MAPQ ≥ 1.
4. `-bq` applies to the bases of `M/=/X`, not to `D`. Reads without qualities: see the table.
5. Identity = matches ÷ (matches + mismatches + number of gaps), from CIGAR and NM.
6. `-s`: of two primary mates that point at each other, the one met first in the file keeps the bases it **counts**; the later one gives up only those. Base quality and
   deletions are evaluated first, so where the first mate has a deletion, a splice or a low-quality base the second one still counts. `-s=first` is the definition of samtools: nothing of the
   later mate counts before the end of the earlier one.
7. No depth limit; alignments are cut at the end of the reference.

The cases in which programs differ (every manifest states them under `definitions`):

| Case | DepthTrace by default | Options | `samtools depth` |
|---|---|---|---|
| No sequence (SEQ is `*`, mostly secondary alignments) | counted by CIGAR like any other read | has no qualities either: with `-bq` see the next line | the same without `-q`; with `-q` none of its bases (development version 327f095), undefined in 1.24 and 1.25, see below |
| No base qualities (QUAL is `*`) | matters only with `-bq`: all bases count, and their number is reported | `-noqual drop` removes the reads, `-noqual noseq` only those without a sequence | equals `-noqual noseq` |
| Deletion `D` | not counted | `-J` counts it whatever `-bq` says (there is no base) | the same with `-J`; with `-q` it looks at the quality of the next base |
| Overlap of two mates | both count | `-s`, `-s=first`, see 6 | `-s` equals `-s=first` |
| Supplementary alignment (0x800) | counted, takes no part in the overlap | `-P` removes it (and secondary ones) | counted; with `-s` it is paired by name only, so it takes part |

### Compared with samtools, mosdepth and PanDepth

“Equal” means measured with these versions and options (`testdata/test_tools.py`; samtools development version 327f095 after 1.25, mosdepth 0.3.15, PanDepth 2.26); others were not tested:

- Default, `-q`, `-x`, `-incl`, `-J`, `-P`, `-minlen`: equal to the corresponding `samtools depth` options at every position.
- `-bq 20 -noqual noseq` equals `samtools depth -q 20`, and `-s=first -P` equals `samtools depth -s -G 0x900` (also with `-q`, `-bq`, `-J` added), at every position. Without `-noqual noseq` the
  first pair differs only at records without a sequence.
- Records without a sequence and samtools 1.24 or 1.25: `depth -q` of these versions does not check how many qualities a record has and takes the bytes of the tags behind it for qualities. The result depends on
  the tags, so samtools itself differs between BAM and CRAM files with the same records. Later versions count none of the bases, like `-noqual noseq`. (This is from the source of both versions; a program built
  without the new check shows all of these differences, and only at these records.)
- Statistics tables: equal to PanDepth in every column, except that PanDepth reads the start of a BED line as 1-based and leaves out a last window of one base.
- Mate overlap has three definitions. Example: R1 `60M9D40M`, R2 `100M` covering the deletion. Depth in the deletion: DepthTrace `-s` 1 (removes bases that both mates count),
  `-s=first` and samtools `depth -s` 0 (skip the later mate up to the end of the earlier one), mosdepth 1 (like DepthTrace `-s`, but only for proper pairs).

`bench/crosscheck.py` (in the Linux and source packages) runs the installed programs on your own data with the commands of `depthtrace recipe`, compares every position and records time, peak memory and output
size; `--strata NAME=FILE.bed` counts ordinary, repeat and low-mappability regions separately, for instance with the
[GIAB stratifications](https://doi.org/10.1038/s41467-024-53260-y) of GRCh37, GRCh38 or CHM13.

## On Linux servers

- **Threads**: without `-t` the program takes the cores it may use (`taskset`, cpusets), but no more than the CPU quota of the container (Docker, Kubernetes; cgroup v1 and v2) and the cores of the batch
  job (`SLURM_CPUS_PER_TASK`, `NCPUS`, `PBS_NUM_PPN`, `NSLOTS`, `LSB_DJOB_NUMPROC`). With more threads than the quota allows, the system keeps pausing the whole process. `depth -h` shows the number and the reason.
- **Memory**: `depth` needs about 5–25 MB per thread. A memory limit of the container is respected in the number of threads and in garbage collection.
- **Data that are not in memory yet** (first use, network or cloud disks) are requested from the disk in advance, so threads need not wait for one read after the other; small scattered targets gain most.
  Files that are in memory are not affected, nor are results. `-profile` shows how much was requested; `DEPTHTRACE_NOAHEAD=1` turns it off.
- **Processors**: x86-64 with AVX2, BMI2 and LZCNT (Intel since 2013, AMD since 2017) and ARM64 (Graviton, Kunpeng and others) have assembly code of their own; others use portable code. There are several ways to
  decompress, and which one is quickest depends on the processor: the program tries them on the first milliseconds of the real data. `depthtrace selftest` prints the speed.

```bash
#!/bin/bash
#SBATCH -c 8 --mem=2G
depthtrace cohort -l samples.tsv -b targets.bed -T 20 -o cohort      # uses the 8 cores of the job
```

## Performance

Wall time in seconds on a 2-core x86-64 cloud machine (1 / 2 threads, median of 5 runs, programs taking turns, files in the page cache). The data are simulated at 30×: short reads (20-Mb reference,
602 MB BAM); short reads with binned qualities (20 Mb) as BAM (233 MB), CRAM 3.0 (100 MB) and CRAM 3.1 (89 MB); long reads (10 Mb, 312 MB BAM). The other tools were built with libdeflate.

| work | program | short | binned qualities, BAM | CRAM 3.0 | CRAM 3.1 | long | memory (MB) |
|---|---|---|---|---|---|---|---|
| 1-kb windows | **DepthTrace** | 1.48 / 0.73 | 0.78 / 0.40 | 0.40 / 0.21 | 0.37 / 0.21 | 0.75 / 0.43 | 19–43 |
|  | PanDepth | 2.26 / 1.59 | 1.27 / 1.00 | 0.79 / 0.60 | 0.73 / 0.56 | 1.52 / 1.08 | 123–156 |
| 1-kb windows, mate overlap once | **DepthTrace** | 1.48 / 0.79 | 0.84 / 0.44 | 0.68 / 0.37 | 0.83 / 0.45 | 0.87 / 0.49 | 18–56 |
|  | mosdepth | 2.35 / 2.37 | 1.34 / 1.40 | 1.28 / 1.04 | 1.46 / 1.27 | 1.31 / 1.18 | 43–97 |
| every position, text | **DepthTrace** | 1.96 / 1.19 | 1.30 / 0.77 | 0.91 / 0.55 | 0.90 / 0.54 | 1.16 / 0.65 | 38–102 |
|  | samtools | 3.20 / 2.47 | 2.02 / 1.69 | 1.49 / 1.29 | 1.44 / 1.31 | 1.90 / 1.35 | 3–18 |
| 500 regions of 300 bp | **DepthTrace** | 0.35 / 0.19 | 0.20 / 0.11 | 0.28 / 0.18 | 0.28 / 0.19 | 0.75 / 0.43 | 15–37 |
|  | PanDepth | 0.47 / 0.41 | 0.28 / 0.28 | 0.42 / 0.40 | 0.41 / 0.44 | 1.26 / 0.99 | 120–145 |
|  | mosdepth | 2.25 / 2.19 | 1.27 / 1.32 | 1.19 / 0.97 | 1.54 / 1.40 | 1.23 / 1.12 | 43–97 |

PanDepth and samtools give the same numbers as DepthTrace (checked in the same runs); mosdepth defines the overlap differently, and insists on a reference for CRAM, which the others do not need for this work.
Cloud machines differ from day to day, so compare within a table only. Not measured: a whole human genome at 30×, AMD processors. All numbers:
`bench/results/fair_matrix_2.6.0.md`; repeat them with `bench/fair_matrix.py`.

**Apple M5 Pro (15 cores, macOS 27.3.1)**: measured by a user with version 2.5.0, 1-kb windows, simulated short reads (20 Mb, 30×), milliseconds.

| threads | 1 | 2 | 4 | 8 | 15 |
|---|---|---|---|---|---|
| BAM | 461 | 215 | 115 | 91 | 60 |
| CRAM 3.1 | 222 | 130 | 69 | 46 | 37 |

**Compared with version 2.5.0** (short reads with binned qualities, 2 threads, median of 7 runs):

| work | BAM, ms | BAM, memory in MB | CRAM 3.1, ms | CRAM 3.1, memory in MB |
|---|---|---|---|---|
| 1-kb windows | 431 → 400 (−7%) | 46 → 23 (−50%) | 227 → 207 (−9%) | 56 → 42 (−25%) |
| overlap of mates once | 450 → 441 | 47 → 23 (−50%) | 486 → 473 | 69 → 53 (−24%) |
| 500 BED regions | 122 → 111 (−9%) | 19 → 17 (−7%) | 187 → 173 (−8%) | 37 → 36 (−5%) |
| one region of 100 kb | 11.1 → 8.6 (−22%) | 14 → 16 (+14%) | 10.3 → 9.7 (−6%) | 15 → 17 (+13%) |
| figure of a chromosome (SVG) | 440 → 417 (−5%) | 45 → 21 (−54%) | 238 → 215 (−9%) | 53 → 40 (−25%) |
| two rules | 576 → 577 | 69 → 63 (−9%) | 349 → 351 | 93 → 90 |
| scan of five rules | 658 → 629 (−4%) | 96 → 65 (−32%) | 690 → 672 | 119 → 100 (−16%) |
| every position | 759 → 704 (−7%) | 49 → 32 (−33%) | 568 → 579 | 70 → 46 (−34%) |
| base quality ≥ 20 | 562 → 533 (−5%) | 64 → 25 (−60%) | 741 → 680 (−8%) | 96 → 64 (−33%) |

- The difference in memory grows with the number of threads. 1-kb windows with 4 threads: BAM 62 → 31 MB, CRAM 3.1 80 → 56 MB; with 8 threads: BAM 87 → 45 MB, CRAM 3.1 112 → 70 MB.
- Small regions take some MB more: the first garbage collection waits until 16 MB are in use, which saves time.

Output size (the 233 MB file): every position DepthTrace 37.5 MB, mosdepth 36.0 MB (runs of equal depth), PanDepth 51.8 MB, samtools 329 MB (plain text); 1-kb windows 0.26, 0.15 and
0.22 MB (samtools has none; mosdepth writes fewer columns).

## Validation

- **Position by position against the real samtools, mosdepth and PanDepth** (`testdata/test_tools.py`, 93 checks, 1,495,000 simulated positions and a 120-kb scenario): equal wherever the definitions agree,
  `-s=first` and `-noqual noseq` included; the options named by `recipe` give the results of its samtools command (30 rules); every documented difference was confirmed with the program concerned.
- **Incomplete indexes** (`testdata/test_index.py`, 708 checks): `.bai`, `.csi` and `.crai` files that lack the beginning, the middle or the end, are empty or belong to another file; one and several
  references; files with unplaced reads only; legal empty files. Results are always those of a correct index, with a message.
- **Indexes with a wrong number** (`testdata/test_proof.py`, 648 checks): nothing is missing, but one number is wrong (a bin, the beginning or end of a chunk, the linear index, a CSI offset; the sequence, start or
  span in a `.crai`), or the index belongs to another file whose blocks have the same sizes; tested with all commands, the manifest, the `index` command and the viewer (what the page says: `test_gui_index.py`, 13 checks). In a larger run, 3,004 such indexes were each used
  for the whole file, one sequence and 6 random regions: version 2.5.0 gave a wrong depth without a message for 445 of them, version 2.6.0 for 2, both of the kind that is
  [named above](#indexes-are-compared-with-the-data) and is found with `-check-index full`.
- **Correct indexes raise no alarm:** 200 public index files (real data, and the test data of samtools, htsjdk and other programs) give the results of version 2.5.0 and no message, except for a BAI file that was
  damaged on purpose for the tests of htsjdk; version 2.6.0 notices it. The BAI and 9 CSI indexes with different bin sizes that samtools makes for each of 24 files (240 in all) give equal results and no message either.
- **Public real data** (`testdata/test_real.py`, 652 checks): 28 alignment files (Illumina, Oxford Nanopore, PacBio; genomes, targets, RNA, ribosome profiling, 10x) from BWA, BWA-MEM2, Isaac,
  STAR, minimap2, pbmm2 and dorado: 1,327,248 alignments, 5,719,490 covered positions, depth up to 153,160. The only deviation is at 4 positions where mosdepth 0.3.15 counts one template
  too few (mates that start at the same position, the first one longer); DepthTrace gives the number of templates, as samtools does. `testdata/fetch_real.sh` downloads the same files.
- **CRAM** (`testdata/test_cram.py`): every record and tag equals the text of `samtools view` for 66 official CRAM 3.0/3.1 files of hts-specs (3 more have no reference sequences and are refused by design), 80 files written by samtools in 20 ways and
  12 public real files; 5 compression methods were also checked with 197 official vectors. All commands and the viewer give the same tables for BAM and CRAM, and the same depth as
  `samtools depth` at every position: 1,989 checks on simulated data, 2,438 on 12 real files (2,710,955 alignments). A missing or different reference, cut or damaged files and
  unsorted input are refused with the reason.
- **Independent reference implementations** in the test scripts recompute every result of the command line, viewer, figures, replay, scan, cohort and bamdiff: 10,824 checks, including damaged files,
  thread counts and CPU instruction sets. The checks of figures turn the curves of the SVG file back into depth and compare them with the per-base depth.
- **ARM64:** unit tests, the self-test and several of these suites give the same results in an emulator.
- **Apple silicon:** a user tested version 2.5.0 on an Apple M5 Pro (macOS 27.3.1): 904,996 checks of the self-test and 3,117 of six test scripts passed, and 59 comparisons with version 2.4.0
  gave equal results; for the times see [Performance](#performance). A separate 2.6.0 test on Apple silicon passed the built-in self-test.
- **Not verified:** real Windows machines and Intel Macs (please run `depthtrace selftest`); a whole human genome at 30×, and on it the comparison by ordinary, repeat and
  low-mappability regions (`bench/crosscheck.py --strata` does that on your data).

## Results of earlier versions that may be too low

**Version 2.6** corrects a case in which depths were too low, or 0, without a message in version 2.5 and before: the index lists everything, but its positions do not fit the file. It belongs to another file whose
blocks happen to have the same sizes, or a number in the index file is damaged. Runs with the file's own, undamaged index are not affected. If in doubt, run `depthtrace index -check in.bam`: if the index does not
fit, what was computed with it has to be computed again.

Version 2.5 corrects two cases in which reads were left out:

1. The index was incomplete or belonged to another file (BAM and CRAM; version 2.4 did not say so).
2. Regions, BED or gene statistics of **CRAM files with an embedded reference or without any**, when the reads are spliced (`N`, RNA data).

`depthtrace recipe` of versions 2.1 to 2.4 wrote a wrong `samtools` command for rules whose `-x` lacks some of the bits of 1796.

## Limits

Input is coordinate-sorted BAM or CRAM (2.1, 3.0, 3.1); convert SAM with samtools. “Unique” relies on the tags of the aligner. The macOS and Windows packages carry no developer certificate. Run `depthtrace selftest` after installation.

## Build

Go 1.24 or later, no other libraries: `go build -o depthtrace .`; `packaging/release.sh` builds all packages; `go test ./...` and `depthtrace selftest` check them,
`sh testdata/run_all.sh ./depthtrace` runs every test script (about 10 minutes; Python 3.9, numpy, 6 GB of memory; samtools and the others are used if installed).

## Licence

MIT, see [LICENSE](LICENSE).
