# QIIME2 Microbiome Analysis Workflow

## Overview
This repository contains a reproducible workflow for performing 16S rRNA gene-based microbiome analysis using [QIIME2](https://qiime2.org/). The workflow is designed for demultiplexed paired-end or single-end sequencing reads and provides a structured, reproducible pipeline for analyzing microbial communities.

The main goal of this workflow is to facilitate:

- Quality control and filtering of raw sequencing data
- Amplicon sequence variant (ASV) inference using DADA2
- Taxonomic classification
- Alpha and beta diversity analyses
- Visualization of microbiome composition

## Prerequisites

- QIIME2 (tested with version 2025.4)
- Conda (to manage dependencies)
- Git (for version control)
- Linux or macOS environment recommended (scripts can run on Windows with WSL)

## Setting Up the Environment
conda env create -f environment.yml

conda activate qiime2-2025.4

qiime --help

## Clone this repository:

```bash
git clone https://github.com/Sandra-Achieng254/qiime2-microbiome-analysis.git
cd qiime2-microbiome-analysis
