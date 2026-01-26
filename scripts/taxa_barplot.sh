#!/bin/bash
#SBATCH --job-name=taxa_barplot
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --output=barplot_%j.out
#SBATCH --error=barplot_%j.err

cd /home/soachieng/qiime2/import
export PATH=/opt/apps/qiime2/2022.2/bin:$PATH

qiime taxa barplot \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file metadata.tsv \
  --o-visualization taxa-barplot.qzv

