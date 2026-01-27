#!/bin/bash
#SBATCH --job-name=core_metrics
#SBATCH --partition=normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=core_metrics_50000_%j.out
#SBATCH --error=core_metrics_50000_%j.err

set -euo pipefail
cd /home/soachieng/qiime2/04_diversity
export PATH=/opt/apps/qiime2/2022.2/bin:$PATH

qiime diversity core-metrics-phylogenetic \
  --i-phylogeny /home/soachieng/qiime2/04_diversity/rooted-tree.qza \
  --i-table /home/soachieng/qiime2/02_denoise/table.qza \
  --p-sampling-depth 40000 \
  --m-metadata-file /home/soachieng/qiime2/00_raw_data/metadata.tsv \
  --output-dir /home/soachieng/qiime2/04_diversity/core_metrics
