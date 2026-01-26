#!/bin/bash
#SBATCH --job-name=taxa_bar_L2_L6
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=bar_L2L6_%j.out
#SBATCH --error=bar_L2L6_%j.err

cd /home/soachieng/qiime2/import
export PATH=/opt/apps/qiime2/2022.2/bin:$PATH

# Ensure metadata exists
if [ ! -f metadata.tsv ]; then
  cat > metadata.tsv <<'EOF'
sample-id
MD5P1
SD5P1
EOF
fi

# Phylum barplot
qiime taxa barplot \
  --i-table table_L2_phylum.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file metadata.tsv \
  --o-visualization taxa-barplot_L2_phylum.qzv

# Genus barplot
qiime taxa barplot \
  --i-table table_L6_genus.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file metadata.tsv \
  --o-visualization taxa-barplot_L6_genus.qzv

