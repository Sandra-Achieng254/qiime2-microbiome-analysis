#!/bin/bash

# ==========================================================
# Script: 04_remove_primers.sh
# Purpose: Remove V3–V4 primer sequences
# Author: Sandra Achieng
# ==========================================================

set -e

INPUT="/home/sandrachieng/16s_RNA_Analysis/qiime2/demux-paired-end.qza"
OUTPUT="/home/sandrachieng/16s_RNA_Analysis/qiime2/demux-trimmed.qza"

echo "Removing primer sequences..."

qiime cutadapt trim-paired \
    --i-demultiplexed-sequences "$INPUT" \
    --p-front-f CCTACGGGTGGCAGCAG \
    --p-front-r GACTACTAGGGTATCTAATCC \
    --p-error-rate 0.1 \
    --p-overlap 17 \
    --p-cores 4 \
    --verbose \
    --o-trimmed-sequences "$OUTPUT"

echo
echo "Primer trimming complete."
