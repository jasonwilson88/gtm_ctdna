# ctDNA KRAS Analysis — CTC202 (PRJNA714799)

This repository contains an end-to-end analysis of KRAS exonic variants in circulating tumor DNA (ctDNA) from patient **CTC202** for my take home exercise for GT Molecular, using public sequencing data from **PRJNA714799** and following the framework of Lim et al., *Scientific Reports* (2021).

---

## Repository Structure

```text
gtm_ctdna/
├── gtm_ctdna.yml                     # Conda environment
├── notebook/
│   └── ctdna_kras_CTC202.ipynb       # Full analysis notebook
├── scripts/
│   └── commands_used.sh              # All command-line steps
├── refs/
│   └── kras_exons.clean.bed          # Unified KRAS exons (hg19)
└── results/
    └── vcf/
        ├── pre.KRAS.vcf.gz
        ├── pre.KRAS.vcf.gz.tbi
        ├── post.KRAS.vcf.gz
        └── post.KRAS.vcf.gz.tbi
```

## Summary of Methods

- ctDNA FASTQs were downloaded via SRA using `prefetch` and `fasterq-dump`.
- Sequence quality was assessed with FastQC + MultiQC (no trimming required).
- FASTQ integrity checks revealed persistent R1/R2 read count mismatches; therefore, reads were aligned in single-end (R1-only) mode to avoid mispaired-read artifacts.
- Reads were aligned to **hg19** using `bwa mem`, followed by sorting, duplicate marking (Picard), and indexing.
- Variants were called with **Mutect2** (tumor-only mode) and filtered with **FilterMutectCalls**.
- KRAS-specific variants were extracted using a unified KRAS exon BED file derived from UCSC `refGene`.
- Analysis, visualization, and interpretation were performed in a Jupyter notebook.

Full reproducible commands are provided in:  
**`scripts/commands_used.sh`**

### Platform & Environment Notes

This analysis was executed on macOS (Apple Silicon, ARM). Several tools used in the original study do not provide osx-arm64 builds (older samtools/bcftools/htslib/VEP). The environment was therefore adapted using ARM-compatible versions of these tools, with key dependencies (e.g., `libdeflate`, `openjdk`) pinned to maintain compatibility.

SnpEff was installed as an annotation option because VEP is not fully supported on osx-arm64; however, due to limited availability of the GRCh37.75 SnpEff database in this environment, automated functional annotation was treated as **optional** and not required for this KRAS-focused analysis. Interpretation relied on genomic coordinates and known KRAS hotspot positions, which is sufficient for determining the presence or absence of clinically relevant KRAS mutations in this context.

These adjustments maintain reproducibility on ARM hardware while preserving alignment with the analytical logic used in the original study.

### FASTQ Integrity and R1-Only Alignment

Initial QC identified persistent R1/R2 read count mismatches in both samples, even after multiple SRA re-downloads. To avoid mispaired-read artifacts, reads were aligned in **single-end (R1-only)** mode, which is suitable for targeted SNV calling in KRAS exons. This decision was made to prioritize data integrity and align with best practices when paired-end consistency cannot be guaranteed.

---

## Key Findings

- Three KRAS-region variants were identified at both baseline and later timepoints, with high and stable allele fractions (AF ≈ 0.83–0.99).
- **No canonical KRAS hotspot mutations** (codons **12, 13, 61, 146**) were detected at either timepoint.
- High-AF, stable variants are consistent with **germline or non-canonical regulatory variation**, not acquired ctDNA subclones.
- Thus, KRAS is unlikely to be the mechanism of cetuximab resistance in this patient. Resistance may arise from:
  - other EGFR/MAPK pathway genes (e.g., BRAF, MAP2K1), or  
  - non-genomic mechanisms, consistent with findings from the original study.

---

## Limitations

- **Tumor-only calling:** No matched PBMC/germline sample; high-AF variants cannot be formally classified as germline.
- **Single-end alignment:** Due to systematic R1/R2 pairing mismatches in SRA FASTQs.
- **Single-gene focus:** Analysis limited to KRAS exons; other genes involved in resistance were not evaluated.
- **Single patient example:** Intended as a demonstration of workflow, not a cohort-level analysis.

---

## Notebook

The complete analysis, including all tables, visualizations, and interpretations, is available in:

📘 **[`notebook/ctdna_kras_CTC202.ipynb`](notebook/ctdna_kras_CTC202.ipynb)**

This notebook walks through:

- KRAS VCF parsing  
- VAF comparison (pre vs post)  
- Protein hotspot schematic  
- Interpretation relative to *Lim et al.*, 2021  
- Vision board for clinical presentation  

---

## Reference

Lim, S. B., et al. (2021). *Circulating tumor DNA dynamics and treatment response in metastatic colorectal cancer.* Scientific Reports, 11, 119.  
BioProject PRJNA714799.

---

