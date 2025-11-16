#!/usr/bin/env bash
set -euo pipefail

############################################
# 0. Project setup
############################################

# Create project structure
mkdir -p gtm_ctdna/{data,refs,results/{qc,bam,vcf,plots},scripts,notebook}
cd ~/Desktop/gtm_ctdna

# (Optional) Initialize git
git init

############################################
# 1. Environment & tools
############################################

# Create and activate analysis environment
# (Run these manually once, here for reference)
# conda env create -f gtm_ctdna.yml
# conda activate gtm_ctdna

# Install SRA Toolkit for fetching reads (one-time)
# mamba install -c bioconda sra-tools

# First-time SRA configuration (interactive)
# vdb-config --interactive

############################################
# 2. Download ctDNA reads from SRA
############################################

# Pre- and post-treatment runs (patient CTC202)
prefetch SRR13973933
prefetch SRR13973934

# Convert .sra to FASTQ (paired-end export; will use R1 only)
fasterq-dump SRR13973933 --split-files -O data/
fasterq-dump SRR13973934 --split-files -O data/

# Compress FASTQs
gzip data/*.fastq

# Standardize filenames
mv data/SRR13973933_1.fastq.gz data/pre_R1.fastq.gz
mv data/SRR13973933_2.fastq.gz data/pre_R2.fastq.gz

mv data/SRR13973934_1.fastq.gz data/post_R1.fastq.gz
mv data/SRR13973934_2.fastq.gz data/post_R2.fastq.gz

# (QC check) Confirm R1/R2 read count mismatch → choose R1-only single-end alignment
gzcat data/pre_R1.fastq.gz  | wc -l
gzcat data/pre_R2.fastq.gz  | wc -l
gzcat data/post_R1.fastq.gz | wc -l
gzcat data/post_R2.fastq.gz | wc -l
# R1 != R2 for both samples → treat reads as single-end for this analysis.

############################################
# 3. Read quality control
############################################

# Per-sample QC
fastqc -o results/qc data/*.fastq.gz

# MultiQC summary
multiqc -o results/qc results/qc

############################################
# 4. Reference genome (hg19) & annotation
############################################

cd ~/Desktop/gtm_ctdna/refs

# Download hg19 reference
wget http://hgdownload.cse.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz
gunzip hg19.fa.gz

# Samtools + Picard indices
samtools faidx hg19.fa
picard CreateSequenceDictionary -R hg19.fa -O hg19.dict

# Download UCSC refGene annotation for hg19
wget http://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz
gunzip refGene.txt.gz

# Extract all KRAS exons from refGene
awk -F'\t' 'BEGIN{OFS="\t"} $13=="KRAS"{ \
  n=$9; \
  split($10,starts,","); \
  split($11,ends,","); \
  for(i=1;i<=n;i++){ \
    if(starts[i]!=""){ print $3, starts[i], ends[i], "KRAS_exon" i } \
  } \
}' refGene.txt > kras_exons.raw.bed

# Sort and merge overlapping exon intervals
bedtools sort -i kras_exons.raw.bed | \
  bedtools merge -i - -c 4 -o collapse > kras_exons.bed

# Simplify exon names
awk 'BEGIN{OFS="\t"} {print $1,$2,$3,"KRAS_exon" NR}' kras_exons.bed > kras_exons.clean.bed

cd ~/Desktop/gtm_ctdna

# Build BWA index for hg19
bwa index refs/hg19.fa

############################################
# 5. Alignment (single-end, R1 only)
############################################

# Pre-treatment (baseline) alignment
bwa mem -t 8 -R '@RG\tID:pre\tSM:pre\tPL:ILLUMINA' refs/hg19.fa \
  data/pre_R1.fastq.gz | \
  samtools view -bS - > results/bam/pre.unsorted.bam

# Post-treatment alignment
bwa mem -t 8 -R '@RG\tID:post\tSM:post\tPL:ILLUMINA' refs/hg19.fa \
  data/post_R1.fastq.gz | \
  samtools view -bS - > results/bam/post.unsorted.bam

############################################
# 6. Sort, mark duplicates, index
############################################

# Sort BAMs
samtools sort -o results/bam/pre.sorted.bam  results/bam/pre.unsorted.bam
samtools sort -o results/bam/post.sorted.bam results/bam/post.unsorted.bam

# Mark PCR/optical duplicates (expected high in ctDNA)
picard MarkDuplicates \
  I=results/bam/pre.sorted.bam \
  O=results/bam/pre.markdup.bam \
  M=results/bam/pre.dup.txt \
  REMOVE_DUPLICATES=false

picard MarkDuplicates \
  I=results/bam/post.sorted.bam \
  O=results/bam/post.markdup.bam \
  M=results/bam/post.dup.txt \
  REMOVE_DUPLICATES=false

# Index BAMs
samtools index results/bam/pre.markdup.bam
samtools index results/bam/post.markdup.bam

# Alignment summaries
samtools flagstat results/bam/pre.markdup.bam
samtools flagstat results/bam/post.markdup.bam

############################################
# 7. Variant calling (Mutect2, tumor-only)
############################################

# Pre-treatment Mutect2
gatk Mutect2 \
  -R refs/hg19.fa \
  -I results/bam/pre.markdup.bam \
  -O results/vcf/pre.unfiltered.vcf.gz

# Post-treatment Mutect2
gatk Mutect2 \
  -R refs/hg19.fa \
  -I results/bam/post.markdup.bam \
  -O results/vcf/post.unfiltered.vcf.gz

# Filter calls
gatk FilterMutectCalls \
  -R refs/hg19.fa \
  -V results/vcf/pre.unfiltered.vcf.gz \
  -O results/vcf/pre.filtered.vcf.gz

gatk FilterMutectCalls \
  -R refs/hg19.fa \
  -V results/vcf/post.unfiltered.vcf.gz \
  -O results/vcf/post.filtered.vcf.gz

############################################
# 8. Restrict to KRAS exons
############################################

bcftools view -R refs/kras_exons.clean.bed results/vcf/pre.filtered.vcf.gz  -Oz -o results/vcf/pre.KRAS.vcf.gz
bcftools view -R refs/kras_exons.clean.bed results/vcf/post.filtered.vcf.gz -Oz -o results/vcf/post.KRAS.vcf.gz

tabix -p vcf results/vcf/pre.KRAS.vcf.gz
tabix -p vcf results/vcf/post.KRAS.vcf.gz

############################################
# 9. (Optional) Annotate KRAS variants (SnpEff)
############################################

# snpeff ann -canon -no-intergenic GRCh37.75 results/vcf/pre.KRAS.vcf.gz  | bgzip > results/vcf/pre.KRAS.ann.vcf.gz
# snpeff ann -canon -no-intergenic GRCh37.75 results/vcf/post.KRAS.vcf.gz | bgzip > results/vcf/post.KRAS.ann.vcf.gz

# tabix -p vcf results/vcf/pre.KRAS.ann.vcf.gz
# tabix -p vcf results/vcf/post.KRAS.ann.vcf.gz