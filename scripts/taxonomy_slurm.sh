#!/bin/bash
#SBATCH --job-name=tax_classify
#SBATCH --partition=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=tax_%j.out
#SBATCH --error=tax_%j.err

cd /home/soachieng/qiime2/import
export PATH=/opt/apps/qiime2/2022.2/bin:$PATH

qiime feature-classifier classify-sklearn \
  --i-classifier /home/soachieng/qiime2/databases/silva-138-99-nb-classifier-2022.2.qza \
  --i-reads rep-seqs.qza \
  --o-classification taxonomy.qza \
  --p-n-jobs 4

