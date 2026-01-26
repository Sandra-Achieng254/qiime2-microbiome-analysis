#!/bin/bash

# SIMPLE QIIME2 16S ANALYSIS
# Usage: ./run_qiime2_simple.sh

echo "=== Starting QIIME2 16S Analysis ==="

# Step 1: Create manifest file
echo "sample-id,forward-absolute-filepath,reverse-absolute-filepath" > manifest.csv
echo "MD5P1,$(pwd)/MD5P1_1.fastq,$(pwd)/MD5P1_2.fastq" >> manifest.csv
echo "SD5P1,$(pwd)/SD5P1_1.fastq,$(pwd)/SD5P1_2.fastq" >> manifest.csv

echo "✅ Created manifest.csv with your samples"

# Step 2: Import into QIIME2
echo "📥 Importing data into QIIME2..."
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path manifest.csv \
  --output-path demux.qza \
  --input-format PairedEndFastqManifestPhred33

echo "✅ Import complete: demux.qza created"

# Step 3: Check data quality
echo "🔍 Checking data quality..."
qiime demux summarize \
  --i-data demux.qza \
  --o-visualization demux.qzv

echo "✅ Quality report: demux.qzv created"

# Step 4: Remove noise (DADA2)
echo "🎛️ Removing noise with DADA2..."
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs demux.qza \
  --p-trunc-len-f 240 \
  --p-trunc-len-r 200 \
  --o-table table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats stats.qza

echo "✅ Denoising complete!"
echo "   - Feature table: table.qza"
echo "   - Representative sequences: rep-seqs.qza"
echo "   - Statistics: stats.qza"

# Step 5: View the results
echo "📊 Generating summary..."
qiime feature-table summarize \
  --i-table table.qza \
  --o-visualization table.qzv

echo "=== ANALYSIS COMPLETE! ==="
echo ""
echo "To view your results:"
echo "1. Open demux.qzv:  qiime tools view demux.qzv"
echo "2. Open table.qzv:  qiime tools view table.qzv"
echo ""
echo "Files created:"
echo "- demux.qza/.qzv   : Your imported data"
echo "- table.qza/.qzv   : Feature table (counts of each bacteria)"
echo "- rep-seqs.qza     : DNA sequences of each bacteria"
echo "- stats.qza        : Processing statistics"