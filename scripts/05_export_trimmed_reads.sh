#!/bin/bash

set -e

INPUT="/home/sandrachieng/16s_RNA_Analysis/qiime2/demux-trimmed.qza"
OUTDIR="/home/sandrachieng/16s_RNA_Analysis/exports/trimmed_fastq"

mkdir -p "$OUTDIR"

echo "Exporting trimmed reads..."

qiime tools export \
    --input-path "$INPUT" \
    --output-path "$OUTDIR"

echo "Done."
