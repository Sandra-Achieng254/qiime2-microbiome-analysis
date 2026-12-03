#!/bin/bash

# ==========================================================
# Script: 08_assign_taxonomy.sh
# Purpose : Assign taxonomy to ASVs using SILVA 138
# Author  : Sandra Achieng
# ==========================================================

set -e

PROJECT="/home/sandrachieng/16s_RNA_Analysis"

CLASSIFIER="$PROJECT/classifier/silva-138-99-nb-classifier.qza"
REP_SEQS="$PROJECT/qiime2/rep-seqs.qza"
OUTDIR="$PROJECT/qiime2"

echo "=============================================="
echo "Assigning taxonomy with SILVA 138"
echo "=============================================="

qiime feature-classifier classify-sklearn \
    --i-classifier "$CLASSIFIER" \
    --i-reads "$REP_SEQS" \
    --p-n-jobs 4 \
    --o-classification "$OUTDIR/taxonomy.qza"

echo
echo "Creating taxonomy visualization..."

qiime metadata tabulate \
    --m-input-file "$OUTDIR/taxonomy.qza" \
    --o-visualization "$OUTDIR/taxonomy.qzv"

echo
echo "=============================================="
echo "Taxonomic assignment completed!"
echo "=============================================="

echo "Outputs:"
echo "  taxonomy.qza"
echo "  taxonomy.qzv"
