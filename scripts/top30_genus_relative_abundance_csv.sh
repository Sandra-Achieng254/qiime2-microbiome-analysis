#!/bin/bash
#SBATCH --job-name=top30_csv
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=top30_csv_%j.out
#SBATCH --error=top30_csv_%j.err

set -euo pipefail

cd /home/soachieng/qiime2/import
export PATH=/opt/apps/qiime2/2022.2/bin:$PATH

# 1) Convert genus counts -> relative frequency
qiime feature-table relative-frequency \
  --i-table table_L6_genus.qza \
  --o-relative-frequency-table relfreq_L6_genus.qza

# 2) Export relfreq table
qiime tools export \
  --input-path relfreq_L6_genus.qza \
  --output-path relfreq_L6_genus_export

biom convert \
  -i relfreq_L6_genus_export/feature-table.biom \
  -o relfreq_L6_genus.tsv \
  --to-tsv

# 3) Build Top 30 + Other and write CSV (Excel-friendly)
python3 - <<'PY'
import re
import csv

# Read TSV, skip BIOM comments
with open("relfreq_L6_genus.tsv", "r", encoding="utf-8") as f:
    lines = [ln.rstrip("\n") for ln in f if not ln.startswith("#")]

header = lines[0].split("\t")
rows = [r.split("\t") for r in lines[1:]]

feature_idx = 0
sample_idxs = list(range(1, len(header)))

# Convert to floats
for r in rows:
    for i in sample_idxs:
        try:
            r[i] = float(r[i])
        except:
            r[i] = 0.0

# Rank by total abundance
rows.sort(key=lambda r: sum(r[i] for i in sample_idxs), reverse=True)

top = rows[:30]
other = rows[30:]

# Sum other
other_row = ["Other"] + [sum(r[i] for r in other) for i in sample_idxs]

final_rows = top + [other_row]

# Prepare output
out_header = ["FeatureID", "Genus"] + header[1:]

def genus_name(t):
    if t == "Other":
        return "Other"
    m = re.search(r"g__([^;]+)", str(t))
    return m.group(1) if m and m.group(1) else str(t)

with open("Top30_Genus_RelativeAbundance.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(out_header)
    for r in final_rows:
        fid = r[feature_idx]
        genus = genus_name(fid)
        values = [v * 100 for v in r[1:]]  # percent
        w.writerow([fid, genus] + values)
PY

