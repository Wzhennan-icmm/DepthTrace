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

func english() bool { return strings.HasPrefix(strings.ToLower(depthTraceEnv("LANG")), "en") }

const usageEn = `DepthTrace %s — auditable BAM sequencing depth: compute, compare, view

Usage:
  depthtrace                           start the graphical viewer (opens a browser)
  depthtrace gui   [options] [a.bam]   start the graphical viewer
  depthtrace depth [options] -i in.bam depth statistics (PanDepth options and output format)
  depthtrace plot  [options] -i in.bam figures straight from the command line (SVG / PDF)
  depthtrace index [options] in.bam    build a .bai/.csi index
  depthtrace compare -i in.bam -R region -A policyA -B policyB -o dir
                                     exact per-base comparison of two counting policies:
                                     difference, exclusive reasons, threshold flips, evidence
  depthtrace evidence -manifest m.json [-R interval]   every record counted differently
  depthtrace replay -manifest m.json   recompute and report input identity, numeric results
                                     and presentation separately
  depthtrace verify -manifest m.json   check result files against the manifest digests
  depthtrace policy [filter options]   write the options as a versioned policy JSON
  depthtrace recipe -A policy          closest samtools depth / mosdepth / PanDepth commands,
                                     with every rule they cannot express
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
	"index": "usage: depthtrace index [-t threads] [-c] in.bam [more.bam]\n",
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
	"replay": `usage: depthtrace replay -manifest review/manifest.json [-o replay/]

Recomputes from the inputs, complete policies, regions and parameters of a manifest and reports:
  input identity   size, mtime, BAM header, index, @SQ (with M5); content digests of the records read
                   or of the whole file when the manifest has them
  numeric results  SHA-256 of the uncompressed text of every output; evidence also without
                   record_id/mate_record (the BGZF offsets)
  presentation     compression, threads, the viewer's view: reported, not part of the verdict
Exit status: 0 = identity verified and every digest equal; 1 = numeric results differ; 3 = numbers
equal but input identity not verified, or a manifest that holds only the total difference.
`,
	"verify": "usage: depthtrace verify -manifest results/manifest.json [-dir results]\n" +
		"Checks result files against the content digests of their manifest without recomputing\n" +
		"(e.g. a result bundle exported from the viewer). Exit status 0 when all match, 1 otherwise.\n",
	"policy": "usage: depthtrace policy [filter options] [-name B] [-o B.json]\n" +
		"Writes the filter options as a versioned counting policy (every field and default written out).\n",
	"recipe": "usage: depthtrace recipe -A policy [-i in.bam] [-R region]\n" +
		"Maps a counting policy onto samtools depth 1.25, mosdepth 0.3.11 and PanDepth 2.26 options, prints\n" +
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
	"s":       "count the overlap of a read pair once: the mate met first in the file keeps its bases (samtools depth -s)",
	"u":       "unique alignments only: drop MAPQ 0, secondary alignments and reads marked as multi-mapped (NH>1, XS>=AS, X0>1, XT:A:R)",
	"unique":  "same as -u",
	"P":       "best alignment only (primary): exclude secondary 0x100 and supplementary 0x800 records; common for long reads",
	"primary": "same as -P",
	"minid":   "minimum identity, gap-compressed: matches / (matches + mismatches + indel events), from NM, =/X or de; 0.9 or 90 (inclusive; de values within 1e-6)",
	"minlen":  "minimum aligned read bases (M/I/=/X, clips excluded)",
	"mapq255": "MAPQ 255 (unavailable) while a MAPQ threshold is set: keep or drop; counted and reported either way",
	"noid":    "reads whose identity cannot be computed while -minid is set (no NM, =/X or de): keep or drop; counted and reported",
	"bq":      "minimum base quality: M/=/X bases below it are not counted (samtools depth -q); CIGAR D has no base and is not affected",
	"noqual":  "reads without base qualities (QUAL '*') while -bq is set: keep (every base counted) or drop; counted and reported",
	"t":       "threads, 0 = all cores; CPU use never exceeds this many cores",
	"threads": "same as -t",
	"zlevel": "compression level of BGZF (.gz) outputs, 1-9: 1 fastest (default); 5 makes window and other tables about 1/8 smaller\n" +
		"and their compression about 4x slower. Per-base depth and the tracks of compare have an encoder of their own at\n" +
		"every level (smaller in total than the general level 9)",
	"profile": "print a performance profile at the end (decompressed blocks incl. repeats, bytes read, stage times, peak memory)",
	"cache":   "block cache (MB) shared by neighbouring tasks; 0 = off",
	// depth
	"depth:i":        "input BAM (coordinate-sorted; with a .bai/.csi index the work is parallel)",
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
	"depth:r":        "reference FASTA (with -c: GC content of windows)",
	"depth:c":        "add a GC(%) column to window output (needs -r)",
	"fmt":            "window output format: pandepth | bedgraph | detail",
	"stdout":         "write the main result (windows > positions > chromosome statistics) as text to standard output",
	"plain":          "uncompressed text outputs (default BGZF .gz)",
	"depth:manifest": "write input identity, the complete counting policy (defaults included) and output digests to this JSON file",
	// plot
	"plot:i":  "input BAM (repeatable, one track per sample)",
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
	"plot:r":  "reference FASTA (with -c: GC track)",
	"plot:c":  "GC content track (needs -r)",
	"title":   "caption under the figure (default: region and filters)",
	"text":    "also write the depth of every position of each figure (zeros included): auto (.depth.txt up to 1 Mb, else .depth.txt.gz) | txt | gz | no",
	"index:c": "always build a CSI index",
	// compare
	"compare:i":   "input BAM (coordinate-sorted, indexed)",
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
	"out":         "same as -o",
	// evidence, replay, verify, policy, recipe
	"manifest":   "manifest.json of a compare run (or exported from the viewer)",
	"evidence:o": "write to this file (default standard output)",
	"replay:o":   "output directory of the recomputation (default replay/ next to the manifest)",
	"dir":        "directory of the result files (default: the manifest's directory)",
	"name":       "policy name",
	"policy:o":   "write to this JSON file (default standard output)",
	"recipe:A":   "counting policy: JSON file or inline form (e.g. \"q=20,s,J\")",
	"recipe:i":   "BAM path written into the commands",
	"recipe:R":   "region written into the commands (1-based inclusive)",
	// gui
	"p":          "port (another one is chosen when it is taken)",
	"host":       "listen address; 0.0.0.0 lets others on the network connect",
	"no-browser": "do not open a browser",
	"no-token":   "no access token (not recommended)",
	"gui:r":      "reference FASTA (GC content)",
	"gui:g":      "load a gene annotation GFF3 / GTF / BED at start",
	"app":        "desktop-app mode: quit a few minutes after the page is closed (automatic in the macOS .app)",
	"plot:cache": "block cache (MB), used when the regions of several figures overlap or are close; 0 = off",
	"gui:cache":  "memory (MB) for summaries of the alignments seen: another filter, window size, pan or zoom is computed from them without reading the BAM; 0 = off",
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
			f.Usage = s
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
