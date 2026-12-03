#!/bin/bash

# ==========================================================
# Script: 13_prevalence_abundance_filter.sh
#
# Purpose:
# Remove rare ASVs after contaminant and non-bacterial
# sequence removal.
#
# Filtering criteria:
#   1. Remove ASVs with fewer than 10 total reads
#   2. Remove ASVs present in fewer than 2 samples
#
# Input:
#   feature-table-filtered.qza
#   rep-seqs-filtered.qza
#
# Output:
#   feature-table-final.qza
#   rep-seqs-final.qza
#   feature-table-final.qzv
#   rep-seqs-final.qzv
#
# ==========================================================

set -e

PROJECT=~/16s_RNA_Analysis
QIIME=${PROJECT}/qiime2
META=${PROJECT}/metadata

TABLE=${QIIME}/feature-table-filtered.qza
REPSEQS=${QIIME}/rep-seqs-filtered.qza
METADATA=${META}/midgut_metadata.tsv

echo "===================================================="
echo "Prevalence and abundance filtering"
echo "===================================================="

# ----------------------------------------------------------
# Step 1: Remove ASVs with <10 reads across the dataset
# ----------------------------------------------------------

echo
echo "Step 1: Abundance filtering..."

qiime feature-table filter-features \
    --i-table ${TABLE} \
    --p-min-frequency 10 \
    --o-filtered-table ${QIIME}/feature-table-abundance.qza

echo "✓ Abundance filtering complete"

# ----------------------------------------------------------
# Step 2: Remove ASVs present in fewer than 2 samples
# ----------------------------------------------------------

echo
echo "Step 2: Prevalence filtering..."

qiime feature-table filter-features \
    --i-table ${QIIME}/feature-table-abundance.qza \
    --p-min-samples 2 \
    --o-filtered-table ${QIIME}/feature-table-final.qza

echo "✓ Prevalence filtering complete"

# ----------------------------------------------------------
# Step 3: Filter representative sequences
# ----------------------------------------------------------

echo
echo "Step 3: Filtering representative sequences..."

qiime feature-table filter-seqs \
    --i-data ${REPSEQS} \
    --i-table ${QIIME}/feature-table-final.qza \
    --o-filtered-data ${QIIME}/rep-seqs-final.qza

echo "✓ Representative sequences filtered"

# ----------------------------------------------------------
# Step 4: Summarize final feature table
# ----------------------------------------------------------

echo
echo "Step 4: Creating feature table summary..."

qiime feature-table summarize \
    --i-table ${QIIME}/feature-table-final.qza \
    --o-visualization ${QIIME}/feature-table-final.qzv \
    --m-sample-metadata-file ${METADATA}

echo "✓ Feature table summary created"

# ----------------------------------------------------------
# Step 5: Summarize representative sequences
# ----------------------------------------------------------

echo
echo "Step 5: Creating representative sequence summary..."

qiime feature-table tabulate-seqs \
    --i-data ${QIIME}/rep-seqs-final.qza \
    --o-visualization ${QIIME}/rep-seqs-final.qzv

echo "✓ Representative sequence summary created"

echo
echo "===================================================="
echo "Filtering complete!"
echo "===================================================="

echo
echo "Generated files:"
echo "  feature-table-final.qza"
echo "  rep-seqs-final.qza"
echo "  feature-table-final.qzv"
echo "  rep-seqs-final.qzv"

