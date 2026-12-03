#!/bin/bash

# ==========================================================
# Script: 06_dada2_denoise.sh
# Purpose : Denoise paired-end 16S rRNA gene sequences
#           using the DADA2 algorithm in QIIME2.
#
# Workflow:
#   1. Filter low-quality reads
#   2. Learn sequencing error model
#   3. Dereplicate identical reads
#   4. Infer Amplicon Sequence Variants (ASVs)
#   5. Merge paired-end reads
#   6. Remove chimeric sequences
#
# Outputs:
#   - Feature table (ASV abundance table)
#   - Representative ASV sequences
#   - Denoising statistics
#
# Author : Sandra Achieng
# Date   : 2026
# ==========================================================

set -e

PROJECT="/home/sandrachieng/16s_RNA_Analysis"

INPUT="$PROJECT/qiime2/demux-trimmed.qza"

OUTDIR="$PROJECT/qiime2"

THREADS=1

echo "======================================================"
echo "Running DADA2 denoising"
echo "======================================================"
echo
echo "Input:"
echo "$INPUT"
echo
echo "Forward truncation length : 280 bp"
echo "Reverse truncation length : 270 bp"
echo "Threads                  : $THREADS"
echo

qiime dada2 denoise-paired \
    --i-demultiplexed-seqs "$INPUT" \
    --p-trunc-len-f 280 \
    --p-trunc-len-r 270 \
    --p-n-threads $THREADS \
    --p-n-reads-learn 250000 \
    --o-table "$OUTDIR/feature-table.qza" \
    --o-representative-sequences "$OUTDIR/rep-seqs.qza" \
    --o-denoising-stats "$OUTDIR/denoising-stats.qza"

echo
echo "======================================================"
echo "DADA2 completed successfully!"
echo "======================================================"
echo
echo "Generated files:"
echo
echo "1. Feature table"
echo "   $OUTDIR/feature-table.qza"
echo
echo "2. Representative sequences"
echo "   $OUTDIR/rep-seqs.qza"
echo
echo "3. Denoising statistics"
echo "   $OUTDIR/denoising-stats.qza"
echo
echo "Next step:"
echo "Summarize the feature table and denoising statistics."
