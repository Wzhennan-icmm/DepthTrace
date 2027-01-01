package main

// English help. Command help is Chinese by default; DEPTHTRACE_LANG=en (or
// `depthtrace help en` for the overview) switches it to English. Messages
// printed while running stay Chinese; output files are language-neutral.

import (
	"flag"
	"fmt"
	"os"
	"strings"
)

func english() bool { return strings.HasPrefix(strings.ToLower(getenv("LANG")), "en") }

// getenv reads DEPTHTRACE_name, or the name the variable had when the
// program was called deptrace.
func getenv(name string) string {
	if v, ok := os.LookupEnv("DEPTHTRACE_" + name); ok {
		return v
	}
	return os.Getenv("DEPTRACE_" + name)
}

const usageEn = `DepthTrace %s — auditable BAM/CRAM sequencing depth: compute, compare, view

Usage:
  depthtrace                            start the graphical viewer (opens a browser)
  depthtrace gui       [options] [a.bam] start the graphical viewer

 compute
  depthtrace depth     -i in.bam -o out  depth statistics (PanDepth options and output format)
  depthtrace plot      -i in.bam -R ...  figures straight from the command line (SVG / PDF)
  depthtrace index     in.bam            build a .bai/.csi/.crai index

 compare two counting rules
  depthtrace compare   -i in.bam -R region -A ruleA -B ruleB -o dir
                                         exact per-base comparison: difference, exclusive reasons,
                                         threshold intervals, evidence, totals by row and by union
  depthtrace intervals -manifest m.json  where the state at a coverage threshold changes (BED), with genes
  depthtrace figure    -manifest m.json  static figure of the comparison (SVG / PDF) and its numbers
  depthtrace evidence  -manifest m.json  every record counted differently in an interval

 more than two
  depthtrace scan      -i in.bam -R region -P name:rule -vary q=10,20
                                         many rules at once: where does the call depend on the rule?
  depthtrace cohort    -l samples.tsv -b targets.bed -o dir
                                         sample x target matrix: recurrently low targets, outlying samples
  depthtrace bamdiff   -1 a.bam -2 b.bam -R region -o dir
                                         the same reads aligned by two workflows, read by read

 reproduce
  depthtrace replay    -manifest m.json  recompute; reports record content, file bytes and results apart
  depthtrace verify    -manifest m.json  check result files against the manifest digests
  depthtrace policy    [filter options]  write the options as a versioned rule JSON
  depthtrace recipe    -A rule           closest samtools depth / mosdepth / PanDepth commands,
                                         with every rule they cannot express
  depthtrace selftest                    check this program on this computer against expected results
  depthtrace version

Run "depthtrace <command> -h" for the options of a command (DEPTHTRACE_LANG=en for English).
Documentation: README.en.md.
`

// enUsage: the first lines of each command's help.
var enUsage = map[string]string{
	"depth": "usage: depthtrace depth -i in.bam -o prefix [-w window] [-b regions.bed] [-g genes.gff] [-a] [options]\n" +
		"Output format as PanDepth: #Chr Start End Length CoveredSite TotalDepth Coverage(%) MeanDepth\n",
	"plot": "usage: depthtrace plot -i a.bam [-i b.bam] (-R region | -b regions.bed | -G genes -g genes.gff) [-o out] [options]\n" +
		"e.g.   depthtrace plot -i a.bam -i b.bam -R chr1:1M-2M -o fig.svg\n" +
		"       depthtrace plot -i a.bam -g genes.gff3 -G TP53,BRCA1 -style point -smooth 15 -o figs/\n",
	"index": "usage: depthtrace index [-t threads] [-c] in.bam [more.bam or .cram]\n       depthtrace index -check in.bam [more.bam or .cram]\n",
	"compare": `usage: depthtrace compare -i in.bam -R region [-b regions.bed] -A policyA -B policyB -o outdir [options]

Counts the same regions under two counting policies in one pass over the BGZF blocks and compares them
exactly: Δ(x) = D_A(x) − D_B(x). Every record whose contribution differs is in one class: A_only (keyed by
B's failing conditions), B_only (keyed by A's), or counting (counted by both, at different positions; causes
count_deletions, base_quality, mate_overlap, mate_transfer). Δ = A_only − B_only + counting at every base.

Policies: a JSON file (depthtrace policy -q 30 -P > B.json) or an inline form such as "default", "q=30,P",
"x=3844,minid=0.95", "s,J,bq=20", "u,mapq255=drop".
Outputs: intervals.tsv, reasons.tsv, depth_*.bedGraph (0-based, half-open), manifest.json, and with
-evidence evidence.tsv.
`,
	"evidence": "usage: depthtrace evidence -manifest review/manifest.json [-R chr1:100,001-101,000] [-o evidence.tsv]\n" +
		"Reads back candidate intervals of a compare run and lists every record counted differently.\n",
	"replay": `usage: depthtrace replay -manifest review/manifest.json [-i moved.bam] [-g genes.gff3] [-o replay/]

Recomputes from the inputs, complete policies, regions and parameters of a manifest (compare, scan,
cohort, bamdiff; also manifests of deptrace and bamdepth) and reports, apart from each other:
  record content   the digest of the alignment records read, independent of recompression
  file bytes       size, mtime, header, index, whole-file SHA-256 when the manifest has them
  results          SHA-256 of the uncompressed text of every output; evidence also without
                   record_id/mate_record (the BGZF offsets)
  presentation     compression, threads, the viewer's view: reported, not part of the verdict
and writes replay_report.json.
Exit status: 0 = record content verified and every digest equal; 1 = results differ; 3 = numbers
equal but the content was not verified, or a manifest that holds only the total difference.
`,
	"figure": "usage: depthtrace figure -manifest review/manifest.json [-R chr1:1M-1.2M | -G genes -g genes.gff] [-o fig.svg] [options]\n" +
		"Draws the comparison of a manifest: depth under A and B, positive and negative contributions, threshold\n" +
		"intervals and genes on one axis; also writes the numbers of the figure (.tsv) and the intervals (.bed).\n",
	"intervals": "usage: depthtrace intervals -manifest review/manifest.json [-T 20] [-state below] [-g genes.gff -G genes -f CDS]\n" +
		"                            [-o low.bed] [-evidence low.tsv]\n" +
		"From \"how many bases fall below the threshold\" to \"where\": contiguous intervals by threshold state, with\n" +
		"genes and main reasons; the reads behind them can be read back at once.\n",
	"scan": `usage: depthtrace scan -i in.bam (-R region | -b regions.bed | -G genes -g genes.gff) -T 20 -P rule [-P rule ...]
                       [-vary q=10,20,30] -o dir

Counts under many rules in one pass and answers whether a low-coverage call depends on a parameter.
Outputs: positions.tsv (least and greatest depth, number of rules that reach T, rules that change the state),
depends_T.bed (bases whose call depends on the rule), intervals.tsv (one row per interval), interval_rules.tsv
(interval x rule), changes.tsv (each rule against the base), pairs.tsv (all pairs, with the compare command),
rules.tsv, manifest.json (works with replay).
Rules: "name:q=30,P,s" or a JSON file, as in compare.
`,
	"cohort": `usage: depthtrace cohort -l samples.tsv (-b targets.bed | -G genes -g genes.gff) -T 20 -o dir [-A rule] [-F 0.95] [-batch name]

Samples x targets: which targets are low in many samples, which samples differ from the cohort.
Outputs: samples.tsv (by outlier score), targets.tsv, recurrent.tsv (recurrently low, by frequency), batches.tsv,
matrix_mean.tsv and matrix_reach_T.tsv (sample x target), cohort.html (interactive), manifest.json (works with replay).
A target whose reference sequence a sample does not have is NA and is left out of numerator and denominator.
`,
	"bamdiff": `usage: depthtrace bamdiff -1 a.bam -2 b.bam (-R region | -b regions.bed | -G genes -g genes.gff) -o dir [-A rule] [-T 20]

The same reads, the same reference, two alignment workflows: compares the depth per base, then matches the records
by read group, name, read end and alignment and puts every record that counts differently into one class (moved,
other CIGAR, other filter result, in one file only, ambiguous ...); the classes add up to the depth difference.
Refuses references whose length or M5 differs.
Outputs: intervals.tsv, classes.tsv, reads.tsv (position, CIGAR, MAPQ and rule result in both files),
depth_1 / depth_2 / delta.bedGraph, threshold_T.bed, manifest.json (works with replay).
`,
	"selftest": `usage: depthtrace selftest [-keep dir] [-json report.json] [-no-gui]

Checks this program on this computer: writes a small simulated BAM, computes the expected depth with plain
loops that share nothing with the engine, then runs index, depth, compare, evidence, figure, intervals, replay,
verify, scan, cohort, bamdiff and the viewer the way a user would and compares every number; small CRAM files
that come with it check the CRAM reader. Synthetic data, no network, none of your files. Exit status 0 when everything passes.
`,
	"verify": "usage: depthtrace verify -manifest results/manifest.json [-dir results]\n" +
		"Checks result files against the content digests of their manifest without recomputing\n" +
		"(e.g. a result bundle exported from the viewer). Exit status 0 when all match, 1 otherwise.\n",
	"policy": "usage: depthtrace policy [filter options] [-name B] [-o B.json]\n" +
		"Writes the filter options as a versioned counting policy (every field and default written out).\n",
	"recipe": "usage: depthtrace recipe -A policy [-i in.bam] [-R region]\n" +
		"Maps a counting policy onto samtools depth 1.25, mosdepth 0.3.15 and PanDepth 2.26 options, prints\n" +
		"runnable commands and lists every rule without an option; bench/crosscheck.py checks them per base.\n",
	"gui": "usage: depthtrace gui [-p port] [-host address] [-t threads] [-r ref.fa] [-g genes.gff3] [a.bam b.bam ...]\n",
}

// enFlag: flag descriptions, "command:flag" before "flag".
var enFlag = map[string]string{
	// read filters (depth, plot, policy)
	"q":       "minimum MAPQ (inclusive)",
	"x":       "exclude reads with any of these FLAG bits (default 1796: unmapped, secondary, QC fail, duplicate)",
	"incl":    "keep only reads with all of these FLAG bits",
	"J":       "count CIGAR D positions as covered (samtools depth -J)",
	"s":       "count the overlap of a read pair once: the mate met first in the file keeps the bases it counts.\n-s=first: the later mate counts nothing before the end of the earlier one, as in samtools depth -s",
	"u":       "unique alignments only: drop MAPQ 0, secondary alignments and reads marked as multi-mapped (NH>1, XS>=AS, X0>1, XT:A:R)",
	"unique":  "same as -u",
	"P":       "best alignment only (primary): exclude secondary 0x100 and supplementary 0x800 records; common for long reads",
	"primary": "same as -P",
	"minid":   "minimum identity, gap-compressed: matches / (matches + mismatches + indel events), from NM, =/X or de; 0.9 or 90 (inclusive; de values within 1e-6)",
	"minlen":  "minimum aligned read bases (M/I/=/X, clips excluded)",
	"mapq255": "MAPQ 255 (unavailable) while a MAPQ threshold is set: keep or drop; counted and reported either way",
	"noid":    "reads whose identity cannot be computed while -minid is set (no NM, =/X or de): keep or drop; counted and reported",
	"bq":      "minimum base quality: M/=/X bases below it are not counted (samtools depth -q); CIGAR D has no base and is not affected (samtools applies the quality of the next base)",
	"noqual":  "reads without base qualities (QUAL '*') while -bq is set: keep (every base counted), drop, or noseq (drop only those without SEQ, like samtools depth -q); counted and reported",
	"t":       "threads, 0 = all cores that a container or batch job allows ({cores}); CPU use never exceeds this many cores",
	"threads": "same as -t",
	"check-index": "how far index files are compared with the data before they are used: quick = whether their numbers agree with each other; the\n" +
		"places a run uses are compared while it reads (default). full = first with every record of the file, which reads it once more",
	"index:check": "build nothing; compare the index files that are there with every record of the data file; exit status 1 if one does not fit",
	"zlevel": "compression level of BGZF (.gz) outputs, 1-9: 1 fastest (default); 5 makes window and other tables about 1/8 smaller\n" +
		"and their compression about 4x slower. Per-base depth and the tracks of compare have an encoder of their own at\n" +
		"every level (smaller in total than the general level 9)",
	"profile": "print a performance profile at the end (decompressed blocks incl. repeats, bytes read, stage times, peak memory)",
	"cache":   "block cache (MB) shared by neighbouring tasks; 0 = off",
	// depth
	"depth:i":        "input BAM or CRAM (coordinate-sorted; without an index one is made first)",
	"depth:o":        "output prefix",
	"depth:w":        "window size (bp): prefix.win.stat.gz (bedtools makewindows -w)",
	"step":           "window step (bp) as bedtools makewindows -s: overlapping sliding windows when smaller than -w; default = -w",
	"depth:b":        "BED regions: prefix.bed.stat.gz",
	"a":              "depth of every position (zeros included): prefix.site.gz",
	"S":              "positions with depth > 0 only: prefix.site.gz",
	"R":              "regions, e.g. chr1 or chr1:1,000-2,000 (repeatable or comma-separated; 1-based inclusive)",
	"depth:g":        "gene annotation GFF3/GTF/BED12: prefix.gene.stat.gz (PanDepth -g)",
	"f":              "feature type for -g: CDS or exon (PanDepth -f)",
	"gene":           "-g per gene, all transcripts merged (default as PanDepth: one row per transcript)",
	"depth:r":        "reference FASTA: with -c the GC content of windows; CRAM input needs it for -minid (its MD5 sums are checked)",
	"depth:c":        "add a GC(%) column to window output (needs -r)",
	"fmt":            "window output format: pandepth | bedgraph | detail",
	"stdout":         "write the main result (windows > positions > chromosome statistics) as text to standard output",
	"plain":          "uncompressed text outputs (default BGZF .gz)",
	"depth:manifest": "write input identity, the complete counting policy (defaults included) and output digests to this JSON file",
	// plot
	"plot:i":  "input BAM or CRAM (repeatable, one track per sample)",
	"plot:b":  "BED file: one figure per line, column 4 as its name",
	"G":       "figures per gene: names/IDs, comma-separated, or @file (one per line); needs -g",
	"plot:g":  "gene annotation GFF3/GTF/BED: gene track",
	"pad":     "with -G: margin on each side as a fraction of the gene length",
	"plot:o":  "output: x.svg / x.pdf for one figure; a directory for several (default depthtrace_plots)",
	"format":  "svg or pdf (default from the -o extension, else svg)",
	"plot:w":  "window size (bp) per point (bedtools makewindows -w), also writes window statistics .win.txt; 0 = automatic (about one bin per pixel)",
	"style":   "style: auto | area | step | line | point | pointline | bar | heat",
	"smooth":  "overlay a smoothed curve (moving average over this many points, e.g. 15)",
	"width":   "figure width (pixels)",
	"height":  "height of each sample track (pixels), 0 = automatic",
	"layout":  "stack (one track per sample) | overlay",
	"y":       "Y axis limit: robust (ignores a few peaks) | max | shared (same for all samples)",
	"ymax":    "fixed Y axis limit",
	"log":     "logarithmic Y axis",
	"env":     "range band: bin | base | none",
	"nomean":  "no mean line",
	"theme":   "light | dark",
	"lang":    "text in the figure: zh | en (PDF is always en)",
	"colors":  "sample colours, comma-separated, e.g. #257de0,#f47230",
	"names":   "sample display names, comma-separated (default @RG SM or the file name)",
	"plot:r":  "reference FASTA: with -c a GC track; CRAM input needs it for -minid (its MD5 sums are checked)",
	"plot:c":  "GC content track (needs -r)",
	"title":   "caption under the figure (default: region and filters)",
	"text":    "also write the depth of every position of each figure (zeros included): auto (.depth.txt up to 1 Mb, else .depth.txt.gz) | txt | gz | no",
	"index:c": "always build a CSI index",
	// compare
	"compare:i":   "input BAM or CRAM (coordinate-sorted)",
	"r":           "reference FASTA the reads were aligned to, for CRAM input (its MD5 sums are checked); needed only by what looks at the bases: -minid, evidence, record digests",
	"bam":         "same as -i",
	"region":      "same as -R",
	"compare:b":   "regions as a BED file (names and order kept)",
	"A":           "policy A: a JSON file (depthtrace policy) or an inline form such as \"default\", \"q=30,P\"",
	"policy-a":    "same as -A",
	"B":           "policy B (as -A)",
	"policy-b":    "same as -B",
	"sensitivity": "sensitivity to undeterminable reads: policy B = policy A with every undeterminable read (MAPQ 255, unknown identity, no base qualities) dropped; Δ can only be ≥ 0 and the threshold losses are the positions whose call depends on such reads",
	"compare:w":   "split each region into windows of this size (bp); 0 = one row per region",
	"T":           "coverage thresholds (comma-separated): bases with A≥T and B<T (lost) and B≥T, A<T (gained)",
	"tracks":      "per-base bedGraph tracks: all (A, B, difference and parts) | delta (difference and parts) | none | auto (all up to 10 Mb in total, else delta)",
	"gz":          "BGZF-compress bedGraph and evidence: auto (over 10 Mb in total) | yes | no",
	"evidence":    "also write evidence.tsv(.gz) with every differing record (or read candidates back later with depthtrace evidence)",
	"identity":    "input identity in the manifest: light (size, mtime, header, index) | records (+ digest of the records in the compared regions, unaffected by recompression) | file (+ SHA-256 of the whole BAM, for archiving)",
	"compare:o":   "output directory",
	"compare:g":   "gene annotation GFF3/GTF/BED: genes of the threshold intervals, gene track in figures; -G looks genes up in it",
	"compare:G":   "regions by gene: names/IDs, comma-separated, or @file; needs -g",
	"compare:f":   "the part of a gene -G takes: gene | exon | CDS",
	"flips": "threshold intervals threshold_T.bed, every compared base joined into runs of one state (newly_below, newly_above, always_low,\n" +
		"always_sufficient): all | changes (the two changes only) | none | auto (all up to 1 Mb in total, else changes)",
	"fig":    "also draw a figure per region: svg, pdf or svg,pdf (depth under A and B, contributions, threshold intervals, genes) with its numbers as .tsv",
	"figbin": "bin of the curves in the figure (bp), 0 = automatic (about one per pixel); drawing only, no effect on statistics",
	"figmax": "at most this many figures, regions with the largest changes first",
	"out":    "same as -o",
	// evidence, replay, verify, policy, recipe
	"manifest":   "manifest.json of a compare run (or exported from the viewer)",
	"evidence:o": "write to this file (default standard output)",
	"replay:o":   "output directory of the recomputation (default replay/ next to the manifest)",
	"dir":        "directory of the result files (default: the manifest's directory)",
	"name":       "policy name",
	"policy:o":   "write to this JSON file (default standard output)",
	"recipe:A":   "counting policy: JSON file or inline form (e.g. \"q=20,s,J\")",
	"recipe:r":   "reference FASTA written into the commands (for CRAM input)",
	"recipe:i":   "BAM or CRAM path written into the commands",
	"recipe:R":   "region written into the commands (1-based inclusive)",
	"replay:i":   "new place of the input file (default: the path in the manifest)",
	"replay:g":   "new place of the annotation (default: the path in the manifest)",
	// figure, intervals
	"figure:g":           "gene annotation GFF3/GTF/BED: gene track",
	"figure:G":           "figures by gene: names/IDs, comma-separated, or @file; needs -g",
	"figure:f":           "the part of a gene -G takes: gene | exon | CDS",
	"figure:o":           "output: x.svg / x.pdf for one figure, a directory for several (default figures/ next to the manifest)",
	"figure:R":           "regions to draw (default: those of the manifest)",
	"intervals:T":        "thresholds, comma-separated (default: those of the manifest)",
	"state":              "states to list, comma-separated: below (A≥T and B<T) | above | low (always low) | ok (always sufficient) | changes (the first two) | all",
	"intervals:g":        "gene annotation GFF3/GTF/BED: adds a genes column; -G looks genes up in it",
	"intervals:G":        "only inside these genes: names/IDs, comma-separated, or @file; needs -g",
	"intervals:f":        "the part of a gene -G takes: gene | exon | CDS",
	"intervals:R":        "only inside these regions",
	"intervals:minlen":   "only intervals of at least this length (bp)",
	"merge":              "join intervals of the same state that are at most this far apart (bp); state_bases still counts only the bases of that state",
	"intervals:o":        "output BED (.gz: BGZF); default standard output",
	"intervals:evidence": "also write the records counted differently in the listed intervals to this TSV",
	// scan, cohort, bamdiff
	"scan:T":     "coverage thresholds (comma-separated)",
	"scan:gz":    "BGZF-compress positions.tsv: auto (over 10 Mb in total) | yes | no",
	"scan:fig":   "also draw a figure per region: svg, pdf or svg,pdf (depth of every rule, where the call depends on the rule, genes) with its numbers as .tsv",
	"figure:max": "at most this many figures when the manifest has many regions, largest changes first",
	"scan:i":     "input BAM or CRAM (coordinate-sorted)",
	"scan:b":     "regions as a BED file (names and order kept)",
	"scan:P":     "a rule: \"name:q=30,P,s\", an inline form or a JSON file (repeatable)",
	"scan:vary":  "change one item of the base rule at a time (repeatable): -vary q=10,20,30 -vary bq=13,20 -vary s -vary P",
	"scan:base":  "name of the base rule (default: the first; without -P the default rule)",
	"scan:o":     "output directory",
	"positions":  "per-position results positions.tsv: all | depends (only where the call depends on the rule) | none | auto (all up to 10 Mb in total, else depends)",
	"scan:g":     "gene annotation GFF3/GTF/BED: genes of the intervals, gene track in figures; -G looks genes up in it",
	"scan:G":     "regions by gene: names/IDs, comma-separated, or @file; needs -g",
	"scan:f":     "the part of a gene -G takes: gene | exon | CDS",
	"cohort:l":   "sample sheet: one BAM or CRAM per line, tab-separated path, sample name, batch (the last two optional; a header line path sample batch is allowed)",
	"cohort:i":   "input BAM or CRAM (repeatable; also as the last arguments)",
	"cohort:b":   "targets as a BED file (one target per line; names and order kept)",
	"cohort:R":   "targets, e.g. chr1:100,001-110,000 (repeatable or comma-separated)",
	"cohort:G":   "targets by gene: names/IDs, comma-separated, or @file; needs -g",
	"cohort:g":   "gene annotation GFF3/GTF/BED: genes of the targets; -G looks genes up in it",
	"cohort:f":   "the part of a gene -G takes: gene | exon | CDS",
	"cohort:A":   "counting rule: a JSON file or an inline form such as \"default\", \"q=30,P\"",
	"cohort:T":   "coverage thresholds (comma-separated); the first one decides what is low",
	"F":          "a target is low when fewer than this share of its bases reaches T (0-1, or 1-100 as a percentage)",
	"batch":      "only these batches (repeatable)",
	"cohort:fig": "also draw a static heat map: svg, pdf or svg,pdf",
	"html":       "write the interactive cohort.html (filter by batch, sort, heat map; one file, works offline)",
	"cohort:o":   "output directory",
	"1":          "first BAM or CRAM (coordinate-sorted)",
	"2":          "second BAM or CRAM: the same reads aligned to the same reference by another workflow",
	"bamdiff:A":  "counting rule for both files: a JSON file or an inline form",
	"bamdiff:B":  "another rule for the second BAM (default: as -A)",
	"bamdiff:b":  "regions as a BED file (names and order kept)",
	"bamdiff:g":  "gene annotation GFF3/GTF/BED: genes of the intervals, gene track in figures; -G looks genes up in it",
	"bamdiff:G":  "regions by gene: names/IDs, comma-separated, or @file; needs -g",
	"bamdiff:f":  "the part of a gene -G takes: gene | exon | CDS",
	"search":     "reads not found in the compared regions of the other file: file = scan the whole file for them | region = do not look (fast; class not_in_region)",
	"bamdiff:o":  "output directory",
	// selftest
	"keep":   "keep the test data and all results in this directory (default: a temporary one, removed at the end)",
	"json":   "write the result to this JSON file",
	"no-gui": "do not test the viewer (opens no port)",
	// gui
	"p":          "port (another one is chosen when it is taken)",
	"host":       "listen address; 0.0.0.0 lets others on the network connect",
	"no-browser": "do not open a browser",
	"no-token":   "no access token (not recommended)",
	"gui:r":      "reference FASTA: GC content; CRAM input needs it for identity filters and the evidence of reads",
	"gui:g":      "load a gene annotation GFF3 / GTF / BED at start",
	"app":        "desktop-app mode: quit a few minutes after the page is closed (automatic in the macOS .app)",
	"plot:cache": "block cache (MB), used when the regions of several figures overlap or are close; 0 = off",
	"gui:cache":  "memory (MB) for summaries of the alignments seen: another filter, window size, pan or zoom is computed from them without reading the file; 0 = off",
}

// localize switches a command's help to English when DEPTHTRACE_LANG=en.
func localize(fs *flag.FlagSet, cmd string) {
	if !english() {
		return
	}
	fs.VisitAll(func(f *flag.Flag) {
		if s, ok := enFlag[cmd+":"+f.Name]; ok {
			f.Usage = s
		} else if s, ok := enFlag[f.Name]; ok {
			f.Usage = strings.Replace(s, "{cores}", coresText(), 1)
		}
	})
	if h, ok := enUsage[cmd]; ok {
		fs.Usage = func() {
			fmt.Fprint(os.Stderr, h)
			fmt.Fprintln(os.Stderr, "options:")
			fs.PrintDefaults()
		}
	}
}
