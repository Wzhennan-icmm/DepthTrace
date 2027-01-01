#!/bin/sh
# Fetch the public alignments that test_real.py was run on: 30 small files from
# https://github.com/nf-core/test-datasets (branch modules, commit e4ced84),
# made with BWA, BWA-MEM2, Isaac, STAR, minimap2, pbmm2 and dorado from
# Illumina, Oxford Nanopore and PacBio reads (about 110 MB).
#   sh testdata/fetch_real.sh DIR && python3 testdata/test_real.py ./depthtrace DIR
set -e
DIR=${1:?usage: fetch_real.sh DIR}
mkdir -p "$DIR"
DIR=$(cd "$DIR" && pwd)
G="$DIR/.nf-core"
[ -d "$G" ] || git clone -q --filter=blob:none --no-checkout --depth 1 --branch modules https://github.com/nf-core/test-datasets "$G"
cd "$G"
git cat-file -e e4ced84917885b8875fe1324a0236ab6f45c0de5 2>/dev/null || git fetch -q --filter=blob:none --depth 1 origin e4ced84917885b8875fe1324a0236ab6f45c0de5
while read -r p; do
  [ -n "$p" ] || continue
  f="$DIR/$(basename "$p")"
  [ -s "$f" ] || git show "e4ced84917885b8875fe1324a0236ab6f45c0de5:data/$p" > "$f"
done <<'LIST'
genomics/homo_sapiens/illumina/bam/NA12878.chr21_22.bam
genomics/homo_sapiens/illumina/bam/NA19401.chr21_22.bam
genomics/homo_sapiens/illumina/bam/HG00349.chr20_1400000-1500000.bam
genomics/homo_sapiens/illumina/bam/HG00350.chr20_1400000-1500000.bam
genomics/homo_sapiens/illumina/bam/HG00351.chr20_1400000-1500000.bam
genomics/homo_sapiens/illumina/bam/HG00358.chr20_1400000-1500000.bam
genomics/homo_sapiens/illumina/bam/test.paired_end.markduplicates.sorted.bam
genomics/homo_sapiens/illumina/bam/test.rna.paired_end.sorted.bam
genomics/homo_sapiens/illumina/bam/test.PGx.CYP2D6.bam
genomics/homo_sapiens/illumina/bam/test_illumina_mt.bam
genomics/homo_sapiens/nanopore/bam/HG002_ont_sv_genotype/HG002_ont_sv_genotype.bam
genomics/homo_sapiens/nanopore/bam/HG002_ont_telomere/HG002_ont_tel_sub.bam
genomics/homo_sapiens/nanopore/bam/savana/colo829.PAU61426.sup.chr22.subset.0.05.bam
genomics/homo_sapiens/nanopore/bam/savana/colo829bl.PAU59807.sup.chr22.subset.0.05.bam
genomics/homo_sapiens/nanopore/bam/test.sorted.phased.bam
genomics/homo_sapiens/pacbio/bam/test.sorted.bam
genomics/homo_sapiens/pacbio/bam/NA037562_downsampled.pbmm2.repeats.phased.bam
genomics/homo_sapiens/pacbio/bam/200080.GRCh38.haplotagged.chrM.downsampled.bam
genomics/homo_sapiens/riboseq_expression/aligned_reads/SRX11780888_chr20.bam
genomics/homo_sapiens/10xgenomics/10x_cr12.bam
genomics/homo_sapiens/scramble/test.bam
genomics/eukaryotes/arabidopsis_thaliana/genome/ont_Col-0_tets_data_Chr1_5mb_7mb.bam
genomics/eukaryotes/saccharomyces_cerevisiae/illumina/bam/test.paired_end.sorted.bam
genomics/mus_musculus/rna_velocity/possorted_genome_bam.bam
genomics/sarscov2/illumina/bam/sars-cov-2_v3.0.0_paired.bam
genomics/sarscov2/nanopore/bam/sars-cov-2_v5.3.2.bam
delete_me/quilt/NA12878.illumina.1.0.bam
delete_me/quilt/NA12878.ont.1.0.bam
delete_me/nanomonsv/input_bam/test_tumor.bam
LIST
ls "$DIR"/*.bam | wc -l
# 12 CRAM files (samtools, GATK, Scramble; about 125 MB) and their references, for
#   python3 testdata/test_cram.py ./depthtrace samtools DIR/cram
mkdir -p "$DIR/cram"
while read -r p n; do
  [ -n "$p" ] || continue
  f="$DIR/cram/$n"
  [ -s "$f" ] || git show "e4ced84917885b8875fe1324a0236ab6f45c0de5:data/$p" > "$f"
done <<'LIST'
delete_me/glimpse/NA12878.chr21.s.1x.cram NA12878.chr21.s.1x.cram
genomics/homo_sapiens/ccnv/paired_end.cram ccnv.paired_end.cram
genomics/homo_sapiens/illumina/cram/test.paired_end.sorted.cram test.paired_end.sorted.cram
genomics/homo_sapiens/illumina/cram/test.rna.paired_end.sorted.cram test.rna.paired_end.sorted.cram
genomics/homo_sapiens/illumina/cram/test2.paired_end.sorted.cram test2.paired_end.sorted.cram
genomics/homo_sapiens/illumina/cram/test.paired_end.markduplicates.sorted.cram test.paired_end.markduplicates.sorted.cram
genomics/homo_sapiens/illumina/cram/test.paired_end.recalibrated.sorted.cram test.paired_end.recalibrated.sorted.cram
genomics/homo_sapiens/illumina/cram/test2.paired_end.markduplicates.sorted.cram test2.paired_end.markduplicates.sorted.cram
genomics/homo_sapiens/illumina/cram/test2.paired_end.recalibrated.sorted.cram test2.paired_end.recalibrated.sorted.cram
genomics/homo_sapiens/illumina/cram/test3.paired_end.recalibrated.sorted.cram test3.paired_end.recalibrated.sorted.cram
genomics/homo_sapiens/nanopore/bam/HG002_ont_telomere/HG002_ont_tel_sub.cram HG002_ont_tel_sub.cram
genomics/homo_sapiens/scramble/test.cram scramble.cram
genomics/homo_sapiens/genome/genome.fasta ref1.fa
genomics/homo_sapiens/genome/chr21/sequence/genome.fasta ref2.fa
genomics/homo_sapiens/scramble/test.fa ref3.fa
genomics/homo_sapiens/ccnv/synthetic_ref.fa ref4.fa
genomics/homo_sapiens/nanopore/bam/HG002_ont_telomere/HG002_ont_tel_sub_ref.fa ref5.fa
LIST
