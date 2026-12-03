#!/bin/bash

# ==========================================================
# Script: 07_summarize_dada2_outputs.sh
# Purpose : Summarize DADA2 outputs
#
# Outputs:
#   - Feature table summary
#   - Representative sequence summary
#   - Denoising statistics visualization
#
# Author : Sandra Achieng
# ==========================================================

set -e

PROJECT="/home/sandrachieng/16s_RNA_Analysis"
OUT="$PROJECT/qiime2"

echo "=============================================="
echo "Summarizing DADA2 outputs"
echo "=============================================="

echo
echo "1. Feature table"

qiime feature-table summarize \
    --i-table "$OUT/feature-table.qza" \
    --o-visualization "$OUT/feature-table-summary.qzv"

echo
echo "2. Representative sequences"

qiime feature-table tabulate-seqs \
    --i-data "$OUT/rep-seqs.qza" \
    --o-visualization "$OUT/rep-seqs.qzv"

echo
echo "3. Denoising statistics"

qiime metadata tabulate \
    --m-input-file "$OUT/denoising-stats.qza" \
    --o-visualization "$OUT/denoising-stats.qzv"

echo
echo "=============================================="
echo "Finished!"
echo "=============================================="
