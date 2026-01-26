#!/bin/bash
#SBATCH --job-name=dada2
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=dada2_%j.out
#SBATCH --error=dada2_%j.err

cd /home/soachieng/qiime2/import
export PATH=/opt/apps/qiime2/2022.2/bin:$PATH

qiime dada2 denoise-paired \
  --i-demultiplexed-seqs paired-end-trimmed-2022.2.qza \
  --p-trunc-len-f 280 \
  --p-trunc-len-r 260 \
  --p-n-threads 8 \
  --o-table table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoising-stats.qza

