#!/bin/bash

# ==========================================================
# Script: 03_summarize_demux.sh
# Purpose: Summarize imported reads
# ==========================================================

set -e

INPUT="/home/sandrachieng/16s_RNA_Analysis/qiime2/demux-paired-end.qza"
OUTDIR="/home/sandrachieng/16s_RNA_Analysis/qiime2"

echo "Generating demultiplexing summary..."

qiime demux summarize \
    --i-data "$INPUT" \
    --o-visualization "$OUTDIR/demux-summary.qzv"

echo
echo "Done!"
echo
echo "Output:"
echo "$OUTDIR/demux-summary.qzv"
