#!/usr/bin/env python3

# ==========================================================
# Script: 13b_negative_control_summary.py
# Purpose : Summarize ASVs present in negative controls
# Author  : Sandra Achieng
# ==========================================================

import pandas as pd
import os

PROJECT = "/home/sandrachieng/16s_RNA_Analysis"

feature_table = f"{PROJECT}/exports/negative_controls/feature-table.tsv"
taxonomy = f"{PROJECT}/exports/negative_controls/taxonomy.tsv"
output = f"{PROJECT}/exports/negative_controls/negative_control_summary.tsv"

# -------------------------------
# Read feature table
# -------------------------------

table = pd.read_csv(
    feature_table,
    sep="\t",
    skiprows=1
)

# Remove BIOM summary row if present
table = table[table["#OTU ID"] != "# Constructed from biom file"]

# Keep only ASVs with counts in B1 or B2
table["B1"] = pd.to_numeric(table["B1"], errors="coerce").fillna(0)
table["B2"] = pd.to_numeric(table["B2"], errors="coerce").fillna(0)

table = table[(table["B1"] > 0) | (table["B2"] > 0)]

# -------------------------------
# Read taxonomy
# -------------------------------

tax = pd.read_csv(taxonomy, sep="\t")

merged = table.merge(
    tax,
    left_on="#OTU ID",
    right_on="Feature ID",
    how="left"
)

merged = merged[[
    "#OTU ID",
    "B1",
    "B2",
    "Taxon",
    "Confidence"
]]

merged = merged.sort_values(
    by=["B1", "B2"],
    ascending=False
)

merged.to_csv(
    output,
    sep="\t",
    index=False
)

print()
print("==========================================")
print("Negative control summary created")
print("==========================================")
print(output)
print(f"\nNumber of contaminant ASVs: {len(merged)}")
