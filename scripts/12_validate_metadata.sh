#!/bin/bash

# ==========================================================
# Script: 12_validate_metadata.sh
# Purpose : Validate and visualize sample metadata
# Author  : Sandra Achieng
# ==========================================================

set -e

PROJECT="/home/sandrachieng/16s_RNA_Analysis"
METADATA="$PROJECT/metadata/midgut_metadata.tsv"
OUTDIR="$PROJECT/qiime2"

echo "=============================================="
echo "Validating metadata"
echo "=============================================="

qiime metadata tabulate \
    --m-input-file "$METADATA" \
    --o-visualization "$OUTDIR/midgut_metadata.qzv"

echo
echo "Metadata validated successfully."

echo
echo "Output:"
echo "$OUTDIR/midgut_metadata.qzv"
