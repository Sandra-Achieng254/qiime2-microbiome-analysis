#!/bin/bash

# ==========================================================
# Script: 14_build_phylogenetic_tree.sh
#
# Purpose:
# Build a phylogenetic tree from the final representative
# sequences for downstream diversity analyses.
#
# Input:
#   rep-seqs-final.qza
#
# Output:
#   aligned-rep-seqs.qza
#   masked-aligned-rep-seqs.qza
#   unrooted-tree.qza
#   rooted-tree.qza
#
# ==========================================================

set -e

PROJECT=~/16s_RNA_Analysis
QIIME=${PROJECT}/qiime2

REP_SEQS=${QIIME}/rep-seqs-final.qza

echo "======================================================"
echo "Building phylogenetic tree"
echo "======================================================"
echo
echo "Input:"
echo "  ${REP_SEQS}"
echo

# ----------------------------------------------------------
# Check input
# ----------------------------------------------------------

if [ ! -f "${REP_SEQS}" ]; then
    echo "ERROR: Cannot find ${REP_SEQS}"
    exit 1
fi

# ----------------------------------------------------------
# Step 1: Multiple sequence alignment (MAFFT)
# ----------------------------------------------------------

echo "Step 1: Aligning representative sequences..."

qiime alignment mafft \
    --i-sequences ${REP_SEQS} \
    --o-alignment ${QIIME}/aligned-rep-seqs.qza

echo "✓ Alignment complete"

# ----------------------------------------------------------
# Step 2: Mask hypervariable positions
# ----------------------------------------------------------

echo
echo "Step 2: Masking alignment..."

qiime alignment mask \
    --i-alignment ${QIIME}/aligned-rep-seqs.qza \
    --o-masked-alignment ${QIIME}/masked-aligned-rep-seqs.qza

echo "✓ Masking complete"

# ----------------------------------------------------------
# Step 3: Build unrooted tree (FastTree)
# ----------------------------------------------------------

echo
echo "Step 3: Building unrooted tree..."

qiime phylogeny fasttree \
    --i-alignment ${QIIME}/masked-aligned-rep-seqs.qza \
    --o-tree ${QIIME}/unrooted-tree.qza

echo "✓ Unrooted tree complete"

# ----------------------------------------------------------
# Step 4: Midpoint root the tree
# ----------------------------------------------------------

echo
echo "Step 4: Rooting tree..."

qiime phylogeny midpoint-root \
    --i-tree ${QIIME}/unrooted-tree.qza \
    --o-rooted-tree ${QIIME}/rooted-tree.qza

echo "✓ Rooted tree complete"

echo
echo "======================================================"
echo "Phylogenetic tree successfully created!"
echo "======================================================"

echo
echo "Generated files:"
echo "  aligned-rep-seqs.qza"
echo "  masked-aligned-rep-seqs.qza"
echo "  unrooted-tree.qza"
echo "  rooted-tree.qza"


