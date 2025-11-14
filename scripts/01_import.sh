#!/bin/bash
# QIIME2 Step 1: Import raw reads as QIIME2 artifacts
# Modify the manifest path and type according to your data

# Example command:
# qiime tools import \
#   --type 'SampleData[PairedEndSequencesWithQuality]' \
#   --input-path metadata/manifest.csv \
#   --output-path results/demux.qza \
#   --input-format PairedEndFastqManifestPhred33V2
