#!/bin/bash

# ==========================================================
# Script: 02_import_reads.sh
# Purpose: Import paired-end FASTQ files into QIIME2
# Author: Sandra Achieng
# ==========================================================

MANIFEST="/home/sandrachieng/16s_RNA_Analysis/metadata/manifest.tsv"

OUTDIR="/home/sandrachieng/16s_RNA_Analysis/qiime2"

mkdir -p "$OUTDIR"

echo "Importing paired-end reads..."

qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path "$MANIFEST" \
  --output-path "$OUTDIR/demux-paired-end.qza" \
  --input-format PairedEndFastqManifestPhred33V2

echo
echo "Import complete."

echo
echo "QIIME2 artifacts:"
ls -lh "$OUTDIR"
