#!/bin/bash

# ==========================================================
# Script: 15_alpha_rarefaction.sh
#
# Purpose:
# Generate alpha rarefaction curves to determine the
# optimal sampling depth for downstream diversity analyses.
#
# Input:
#   feature-table-final.qza
#   rooted-tree.qza
#   midgut_metadata.tsv
#
# Output:
#   alpha-rarefaction.qzv
#
# ==========================================================

set -e

PROJECT=~/16s_RNA_Analysis
QIIME=${PROJECT}/qiime2
META=${PROJECT}/metadata

TABLE=${QIIME}/feature-table-final.qza
TREE=${QIIME}/rooted-tree.qza
METADATA=${META}/midgut_metadata.tsv

# ----------------------------------------------------------
# Check input files
# ----------------------------------------------------------

for FILE in "$TABLE" "$TREE" "$METADATA"
do
    if [ ! -f "$FILE" ]; then
        echo "ERROR: Cannot find $FILE"
        exit 1
    fi
done

echo "======================================================"
echo "Generating alpha rarefaction curves"
echo "======================================================"
echo

# ----------------------------------------------------------
# Maximum depth
# ----------------------------------------------------------
#
# Set this close to the smallest library size after filtering.
# We will adjust it later if necessary.
#
# ----------------------------------------------------------

SAMPLING_DEPTH=38000

echo "Sampling depth: ${SAMPLING_DEPTH}"
echo

qiime diversity alpha-rarefaction \
    --i-table ${TABLE} \
    --i-phylogeny ${TREE} \
    --p-max-depth ${SAMPLING_DEPTH} \
    --m-metadata-file ${METADATA} \
    --o-visualization ${QIIME}/alpha-rarefaction.qzv

echo
echo "======================================================"
echo "Alpha rarefaction complete!"
echo "======================================================"

echo
echo "Output:"
echo "  ${QIIME}/alpha-rarefaction.qzv"

echo
echo "Open the visualization with:"
echo
echo "qiime tools view ${QIIME}/alpha-rarefaction.qzv"
