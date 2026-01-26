# QIIME2 Microbiome Analysis Workflow

## Overview
This repository contains a reproducible workflow for performing 16S rRNA gene-based microbiome analysis using [QIIME2](https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py310-linux-conda.yml). The workflow is designed for demultiplexed paired-end or single-end sequencing reads and provides a structured, reproducible pipeline for analyzing microbial communities.

The main goal of this workflow is to facilitate:

- Quality control and filtering of raw sequencing data
- Amplicon sequence variant (ASV) inference using DADA2
- Taxonomic classification
- Alpha and beta diversity analyses
- Visualization of microbiome composition

```text
Raw sequencing data
(FASTQ.gz; forward and reverse reads)
│
├── Preprocessing & Quality Control
│   ├── Primer trimming (Cutadapt)
│   │     • Removal of 16S V3–V4 primer sequences
│   │
│   ├── Quality assessment & filtering (fastp)
│   │     • Per-base quality scoring (Q20 / Q30)
│   │     • Removal of low-quality reads
│   │     • Removal of reads with ambiguous bases (N)
│   │     • Read length assessment
│   │
│   └── Output:
│         • High-quality, primer-free FASTQ.gz files
│
├── Denoising & ASV Inference (QIIME 2 – DADA2)
│   ├── Error model learning
│   ├── Quality filtering
│   ├── Paired-end read merging
│   ├── Chimera detection and removal
│   └── ASV inference (single-nucleotide resolution)
│
│   └── Output:
│         • Feature (ASV) table (.qza / .tsv)
│         • Representative ASV sequences (.fasta / .qza)
│         • Denoising statistics
│
├── Taxonomic Assignment
│   ├── Taxonomy classification (Naive Bayes / BLAST-based)
│   │     • Reference database: SILVA (v138)
│   │
│   └── Output:
│         • Taxonomy table (kingdom → genus/species)
│         • Annotated ASV sequences
│
├── Phylogenetic Analysis
│   ├── Multiple sequence alignment (MAFFT)
│   ├── Phylogenetic tree construction (FastTree)
│
│   └── Output:
│         • Rooted phylogenetic tree
│
├── Community Composition Analysis
│   ├── Taxonomic aggregation (genus level)
│   ├── Relative abundance calculation
│   ├── Visualization:
│   │     • Genus-level bar plots (Top 30 + Other)
│   │     • Taxonomy heatmaps
│   │     • Krona plots (interactive)
│
│   └── Output:
│         • Abundance tables (.xlsx / .tsv)
│         • Publication-ready figures
│
├── Diversity Analysis
│   ├── Rarefaction to uniform depth (40,000 reads)
│   │
│   ├── Alpha diversity
│   │     • Observed ASVs
│   │     • Shannon diversity
│   │     • Pielou’s evenness
│   │     • Faith’s phylogenetic diversity
│   │
│   ├── Beta diversity
│   │     • Bray–Curtis (abundance-based)
│   │     • Jaccard (presence–absence)
│   │     • Unweighted UniFrac (phylogenetic presence–absence)
│   │     • Weighted UniFrac (phylogeny + abundance)
│   │
│   └── Output:
│         • Distance matrices
│         • PCoA coordinates
│         • Rarefaction curves
│
└── Data Export & Downstream Analysis
    ├── Export of QIIME 2 artifacts
    ├── Import into R
    └── Custom visualization and interpretation
```

## Prerequisites

- QIIME2 (tested with version 2024.10.1)
- Conda (to manage dependencies)
- Git (for version control)
- Linux or macOS environment recommended (scripts can run on Windows with WSL)

## Setting Up the Environment
conda env create -f environment.yml

conda activate qiime2

qiime --help

## Clone this repository:

```bash
git clone https://github.com/Sandra-Achieng254/qiime2-microbiome-analysis.git
cd qiime2-microbiome-analysis
