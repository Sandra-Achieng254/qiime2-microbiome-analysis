#!/bin/bash
#SBATCH --job-name=stacked_bar_ord
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=stacked_bar_ord_%j.out
#SBATCH --error=stacked_bar_ord_%j.err

set -euo pipefail
cd /home/soachieng/qiime2/import

PY=/opt/apps/qiime2/2022.2/bin/python

$PY - <<'PY'
import pandas as pd
import matplotlib.pyplot as plt

# --------------------
# Load data
# --------------------
df = pd.read_csv("Top30_Genus_RelativeAbundance_PerSample.csv")

sample_cols = [c for c in df.columns if c not in ("Rank", "Genus")]

# Convert percentages "43.2%" -> 43.2
for c in sample_cols:
    df[c] = (
        df[c].astype(str)
              .str.replace("%", "", regex=False)
              .astype(float)
    )

# --------------------
# Reorder taxa:
# Unassigned (bottom) → Other → rest (rank order)
# --------------------
unassigned = df[df["Genus"] == "Unassigned"]
other = df[df["Genus"] == "Other"]
rest = df[~df["Genus"].isin(["Unassigned", "Other"])].sort_values("Rank")

df_plot = pd.concat([unassigned, other, rest], ignore_index=True)

# --------------------
# Plot
# --------------------
fig, ax = plt.subplots(figsize=(8, 5), dpi=300)

bottom = [0.0] * len(sample_cols)

for _, row in df_plot.iterrows():
    vals = row[sample_cols].values
    ax.bar(
        sample_cols,
        vals,
        bottom=bottom,
        label=row["Genus"],
        linewidth=0
    )
    bottom = [b + v for b, v in zip(bottom, vals)]

# --------------------
# Styling (publication-ready)
# --------------------
ax.set_ylabel("Relative abundance (%)", fontsize=11)
ax.set_ylim(0, 100)
ax.set_title("Genus-level relative abundance (Top 30 + Other)", fontsize=12)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.legend(
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    frameon=False,
    fontsize=7,
    title="Genus",
    title_fontsize=8
)

plt.tight_layout()

plt.savefig("stacked_barplot_top30_ordered.png", dpi=600, bbox_inches="tight")
plt.savefig("stacked_barplot_top30_ordered.pdf", bbox_inches="tight")

print("DONE: stacked_barplot_top30_ordered.(png/pdf)")
PY

