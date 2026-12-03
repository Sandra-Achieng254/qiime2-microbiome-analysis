#!/bin/bash

# ==========================================================
# Script: 12_remove_non_bacterial_features.sh
#
# Purpose:
# Remove mitochondria, chloroplasts and unassigned ASVs
# after decontam filtering.
#
# Input:
#   feature-table-decontam.qza
#   rep-seqs.qza
#   taxonomy.qza
#
# Output:
#   feature-table-filtered.qza
#   rep-seqs-filtered.qza
#   feature-table-filtered.qzv
#
# ==========================================================

set -e

PROJECT=~/16s_RNA_Analysis
QIIME=${PROJECT}/qiime2
META=${PROJECT}/metadata

TABLE=${QIIME}/feature-table-decontam.qza
REPSEQS=${QIIME}/rep-seqs.qza
TAXONOMY=${QIIME}/taxonomy.qza
METADATA=${META}/midgut_metadata.tsv

echo "===================================================="
echo "Removing mitochondria, chloroplasts and unassigned ASVs"
echo "===================================================="

# ==========================================================
# STEP 1: Filter feature table
# ==========================================================

echo
echo "Filtering feature table..."

qiime taxa filter-table \
  --i-table ${TABLE} \
  --i-taxonomy ${TAXONOMY} \
  --p-exclude mitochondria,chloroplast,eukaryota,Unassigned \
  --p-mode contains \
  --o-filtered-table ${QIIME}/feature-table-filtered.qza

echo "✓ Feature table filtered"

# ==========================================================
# STEP 2: Filter representative sequences
# ==========================================================

echo
echo "Filtering representative sequences..."

qiime taxa filter-seqs \
  --i-sequences ${REPSEQS} \
  --i-taxonomy ${TAXONOMY} \
  --p-exclude mitochondria,chloroplast,Unassigned \
  --p-mode contains \
  --o-filtered-sequences ${QIIME}/rep-seqs-filtered.qza

echo "✓ Representative sequences filtered"

# ==========================================================
# STEP 3: Summarize filtered feature table
# ==========================================================

echo
echo "Creating feature table summary..."

qiime feature-table summarize \
  --i-table ${QIIME}/feature-table-filtered.qza \
  --o-visualization ${QIIME}/feature-table-filtered.qzv \
  --m-sample-metadata-file ${METADATA}

echo "✓ Summary created"

echo
echo "===================================================="
echo "Filtering complete!"
echo "===================================================="

echo
echo "Generated files:"
echo "  feature-table-filtered.qza"
echo "  rep-seqs-filtered.qza"
echo "  feature-table-filtered.qzv"


