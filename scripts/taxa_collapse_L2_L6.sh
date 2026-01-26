#!/bin/bash
#SBATCH --job-name=tax_collapse
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=collapse_%j.out
#SBATCH --error=collapse_%j.err

cd /home/soachieng/qiime2/import
export PATH=/opt/apps/qiime2/2022.2/bin:$PATH

# Phylum (Level 2)
qiime taxa collapse \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-level 2 \
  --o-collapsed-table table_L2_phylum.qza

# Genus (Level 6)
qiime taxa collapse \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-level 6 \
  --o-collapsed-table table_L6_genus.qza

