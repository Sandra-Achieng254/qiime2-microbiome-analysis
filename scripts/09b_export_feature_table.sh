#!/bin/bash

echo "======================================"
echo "Exporting feature table for decontam"
echo "======================================"

mkdir -p ~/16s_RNA_Analysis/decontam

qiime tools export \
  --input-path ~/16s_RNA_Analysis/qiime2/feature-table.qza \
  --output-path ~/16s_RNA_Analysis/decontam

biom convert \
  -i ~/16s_RNA_Analysis/decontam/feature-table.biom \
  -o ~/16s_RNA_Analysis/decontam/feature-table.tsv \
  --to-tsv

echo
echo "Finished."
