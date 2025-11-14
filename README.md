# QIIME2 Microbiome Analysis Workflow

## Overview
This repository contains a reproducible workflow for performing 16S rRNA gene-based microbiome analysis using [QIIME2](https://qiime2.org/). The workflow is designed for demultiplexed paired-end or single-end sequencing reads and provides a structured, reproducible pipeline for analyzing microbial communities.

The main goal of this workflow is to facilitate:

- Quality control and filtering of raw sequencing data
- Amplicon sequence variant (ASV) inference using DADA2
- Taxonomic classification
- Alpha and beta diversity analyses
- Visualization of microbiome composition

## Repository Structure
qiime2-microbiome-analysis/
│
├── README.md # Project description and instructions
├── qiime2_workflow.sh # Master script to run the complete workflow
├── environment.yml # Conda environment specification for QIIME2
│
├── scripts/ # Individual step scripts
│ ├── 01_import.sh # Import raw reads into QIIME2 artifacts
│ ├── 02_dada2.sh # Denoising and ASV inference
│ ├── 03_taxonomy.sh # Taxonomic classification
│ └── 04_diversity.sh # Alpha and beta diversity analysis
│
├── metadata/ # Sample metadata and manifest files
│ ├── manifest.csv # Mapping of FASTQ files to sample IDs
│ └── sample_metadata.tsv # Sample metadata with experimental variables
│
├── results/ # Output artifacts from QIIME2
└── visuals/ # Figures, plots, and summaries

## Prerequisites

- QIIME2 (tested with version 2025.4)
- Conda (to manage dependencies)
- Git (for version control)
- Linux or macOS environment recommended (scripts can run on Windows with WSL)

## Setting Up the Environment
conda env create -f environment.yml
conda activate qiime2-2025.4
qiime --help

1. Clone this repository:

```bash
git clone https://github.com/Sandra-Achieng254/qiime2-microbiome-analysis.git
cd qiime2-microbiome-analysis
