#!/bin/bash

# ============================================================
# SCRIPT 16: EXPORT FINAL DATASET TO R
# ============================================================

set -e

echo "====================================================="
echo "Exporting final microbiome dataset for R"
echo "====================================================="

# ------------------------------------------------------------
# Create output directory
# ------------------------------------------------------------

mkdir -p ~/16s_RNA_Analysis/R_input
mkdir -p ~/16s_RNA_Analysis/R_input/tree

# ------------------------------------------------------------
# Export final feature table
# ------------------------------------------------------------

echo ""
echo "Exporting feature table..."

qiime tools export \
  --input-path ~/16s_RNA_Analysis/qiime2/feature-table-final.qza \
  --output-path ~/16s_RNA_Analysis/R_input

 biom convert \
  -i ~/16s_RNA_Analysis/R_input/feature-table.biom \
  -o ~/16s_RNA_Analysis/R_input/feature-table.tsv \
  --to-tsv

# ------------------------------------------------------------
# Export taxonomy
# ------------------------------------------------------------

echo ""
echo "Exporting taxonomy..."

qiime tools export \
  --input-path ~/16s_RNA_Analysis/qiime2/taxonomy.qza \
  --output-path ~/16s_RNA_Analysis/R_input

# ------------------------------------------------------------
# Export rooted phylogenetic tree
# ------------------------------------------------------------

echo ""
echo "Exporting rooted phylogenetic tree..."

qiime tools export \
  --input-path ~/16s_RNA_Analysis/qiime2/rooted-tree.qza \
  --output-path ~/16s_RNA_Analysis/R_input/tree

# ------------------------------------------------------------
# Copy metadata
# ------------------------------------------------------------

echo ""
echo "Copying metadata..."

cp \
~/16s_RNA_Analysis/metadata/midgut_metadata_final.tsv \
~/16s_RNA_Analysis/R_input/

# ------------------------------------------------------------
# Finished
# ------------------------------------------------------------

echo ""
echo "====================================================="
echo "Export complete!"
echo "====================================================="

echo ""
echo "Files exported to:"
echo "~/16s_RNA_Analysis/R_input/"
echo ""

ls -lh ~/16s_RNA_Analysis/R_input

echo ""
echo "Tree:"
ls -lh ~/16s_RNA_Analysis/R_input/tree

echo ""
echo "Ready for phyloseq!"
