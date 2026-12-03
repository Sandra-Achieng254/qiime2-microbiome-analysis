#!/bin/bash

# ==========================================================
# Script: 01_create_manifest.sh
# Purpose: Create a QIIME2 V2 paired-end manifest
# Author: Sandra Achieng
# ==========================================================

set -e

RAW_DIR="/home/sandrachieng/16s_RNA_Analysis/raw_data/EN00012221"
OUT_DIR="/home/sandrachieng/16s_RNA_Analysis/metadata"

mkdir -p "$OUT_DIR"

MANIFEST="$OUT_DIR/manifest.tsv"

# Create header
printf "sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n" > "$MANIFEST"

for f in "$RAW_DIR"/*_1.fastq.gz
do
    sample=$(basename "$f" _1.fastq.gz)
    reverse="${f/_1.fastq.gz/_2.fastq.gz}"

    printf "%s\t%s\t%s\n" \
        "$sample" \
        "$f" \
        "$reverse" >> "$MANIFEST"
done

echo "Manifest created successfully."

echo
echo "Number of samples:"
tail -n +2 "$MANIFEST" | wc -l

echo
echo "Preview:"
head "$MANIFEST"
