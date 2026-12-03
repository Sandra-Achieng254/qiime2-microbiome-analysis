#!/bin/bash

# ==========================================================
# Script: 11_import_decontam_table.sh
# Purpose:
#   Import the decontam-cleaned feature table back into QIIME2
#
# Input:
#   decontam/feature-table-decontam.tsv
#
# Output:
#   qiime2/feature-table-decontam.qza
#   qiime2/feature-table-decontam.qzv
#
# Author: Sandra Achieng
# ==========================================================

set -e

PROJECT=~/16s_RNA_Analysis

DECONTAM_DIR=${PROJECT}/decontam
QIIME_DIR=${PROJECT}/qiime2

INPUT_TABLE=${DECONTAM_DIR}/feature-table-decontam.tsv
BIOM_TABLE=${DECONTAM_DIR}/feature-table-decontam.biom

OUTPUT_TABLE=${QIIME_DIR}/feature-table-decontam.qza
OUTPUT_SUMMARY=${QIIME_DIR}/feature-table-decontam.qzv

echo "===================================================="
echo "Importing decontam-cleaned feature table"
echo "===================================================="
echo

# ----------------------------------------------------------
# Check input
# ----------------------------------------------------------

if [ ! -f "$INPUT_TABLE" ]; then
    echo "ERROR: Cannot find:"
    echo "$INPUT_TABLE"
    exit 1
fi

# ----------------------------------------------------------
# Convert TSV to BIOM
# ----------------------------------------------------------

echo "Converting TSV to BIOM..."

biom convert \
    -i "$INPUT_TABLE" \
    -o "$BIOM_TABLE" \
    --table-type="OTU table" \
    --to-hdf5

echo
echo "BIOM table created."

# ----------------------------------------------------------
# Import into QIIME2
# ----------------------------------------------------------

echo
echo "Importing BIOM table into QIIME2..."

qiime tools import \
    --input-path "$BIOM_TABLE" \
    --type 'FeatureTable[Frequency]' \
    --input-format BIOMV210Format \
    --output-path "$OUTPUT_TABLE"

echo
echo "Feature table imported."

# ----------------------------------------------------------
# Summarize feature table
# ----------------------------------------------------------

echo
echo "Creating feature table summary..."

qiime feature-table summarize \
    --i-table "$OUTPUT_TABLE" \
    --o-visualization "$OUTPUT_SUMMARY"

echo
echo "===================================================="
echo "Import complete!"
echo "===================================================="
echo
echo "Outputs:"
echo "  Feature table:"
echo "    $OUTPUT_TABLE"
echo
echo "  Summary:"
echo "    $OUTPUT_SUMMARY"
echo
echo "Expected summary:"
echo "  Samples : 52"
echo "  ASVs    : 4372"
echo

