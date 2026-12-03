#!/bin/bash

# ==========================================================
# Script: 05_summarize_trimmed_reads.sh
# Purpose : Summarize primer-trimmed paired-end reads
#            and generate quality plots for selecting
#            DADA2 trimming parameters.
#
# Author  : Sandra Achieng
# Date    : 2026
# ==========================================================

set -e

# Define directories
PROJECT="/home/sandrachieng/16s_RNA_Analysis"
INPUT="$PROJECT/qiime2/demux-trimmed.qza"
OUTPUT="$PROJECT/qiime2/demux-trimmed-summary.qzv"

echo "=============================================="
echo " Summarizing primer-trimmed reads"
echo "=============================================="

qiime demux summarize \
    --i-data "$INPUT" \
    --o-visualization "$OUTPUT"

echo
echo "=============================================="
echo " Summary completed successfully!"
echo "=============================================="
echo
echo "Output file:"
echo "$OUTPUT"
echo
echo "Open the .qzv file using:"
echo "https://view.qiime2.org"
echo
