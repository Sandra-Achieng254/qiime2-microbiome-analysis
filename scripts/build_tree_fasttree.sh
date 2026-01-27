#!/bin/bash
#SBATCH --job-name=tree
#SBATCH --partition=normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=04_diversity/logs/tree_%j.out
#SBATCH --error=04_diversity/logs/tree_%j.err

set -euo pipefail

cd /home/soachieng/qiime2

# QIIME2 (keep this if it works on your HPC)
export PATH=/opt/apps/qiime2/2022.2/bin:$PATH

# Make sure output + log dirs exist
mkdir -p 04_diversity/logs

qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences 02_denoise/rep-seqs.qza \
  --o-alignment 04_diversity/aligned-rep-seqs.qza \
  --o-masked-alignment 04_diversity/masked-aligned-rep-seqs.qza \
  --o-tree 04_diversity/unrooted-tree.qza \
  --o-rooted-tree 04_diversity/rooted-tree.qza

