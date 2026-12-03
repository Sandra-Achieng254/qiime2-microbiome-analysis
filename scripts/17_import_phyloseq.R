#!/usr/bin/env Rscript

# ============================================================
# SCRIPT 01: Import microbiome data into phyloseq
# ============================================================

rm(list = ls())

cat("=========================================\n")
cat("Importing microbiome dataset\n")
cat("=========================================\n\n")

# ------------------------------------------------------------
# Load packages
# ------------------------------------------------------------

library(phyloseq)
library(biomformat)
library(ape)
library(tidyverse)

# ------------------------------------------------------------
# Define input directory
# ------------------------------------------------------------

input_dir <- "~/16s_RNA_Analysis/R_input"

# ------------------------------------------------------------
# Import feature table
# ------------------------------------------------------------


cat("Reading feature table...\n")

otu <- read.delim(
  file.path(input_dir, "feature-table.tsv"),
  skip = 1,
  row.names = 1,
  check.names = FALSE
)

otu <- as.matrix(otu)

OTU <- otu_table(otu, taxa_are_rows = TRUE)

# ------------------------------------------------------------
# Import taxonomy
# ------------------------------------------------------------

cat("Reading taxonomy...\n")

taxonomy <- read.delim(
  file.path(input_dir, "taxonomy.tsv"),
  sep="\t",
  header=TRUE,
  stringsAsFactors=FALSE
)

# Split taxonomy string

tax <- taxonomy %>%
  separate(
    Taxon,
    into=c(
      "Kingdom",
      "Phylum",
      "Class",
      "Order",
      "Family",
      "Genus",
      "Species"
    ),
    sep=";",
    fill="right"
  )

rownames(tax) <- tax$Feature.ID

tax <- tax %>%
  select(
    Kingdom,
    Phylum,
    Class,
    Order,
    Family,
    Genus,
    Species
  )

tax <- as.matrix(tax)

TAX <- tax_table(tax)

# ------------------------------------------------------------
# Import metadata
# ------------------------------------------------------------

cat("Reading metadata...\n")

metadata <- read.delim(
  file.path(input_dir, "midgut_metadata_final.tsv"),
  row.names = 1,
  sep="\t",
  check.names=FALSE
)

META <- sample_data(metadata)

# ------------------------------------------------------------
# Import rooted tree
# ------------------------------------------------------------

cat("Reading phylogenetic tree...\n")

TREE <- read_tree(
  file.path(input_dir,
            "tree",
            "tree.nwk")
)

# ------------------------------------------------------------
# Merge everything
# ------------------------------------------------------------

cat("Creating phyloseq object...\n")

ps <- merge_phyloseq(
  otu,
  TAX,
  META,
  TREE
)

# ------------------------------------------------------------
# Remove taxa with zero abundance
# ------------------------------------------------------------

ps <- prune_taxa(
  taxa_sums(ps) > 0,
  ps
)

# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n")
cat("=========================================\n")
cat("Phyloseq object created successfully\n")
cat("=========================================\n\n")

cat("Samples :", nsamples(ps), "\n")
cat("ASVs    :", ntaxa(ps), "\n\n")

print(rank_names(ps))

# ------------------------------------------------------------
# Save object
# ------------------------------------------------------------

dir.create(
  "~/16s_RNA_Analysis/R_analysis/objects",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  ps,
  "~/16s_RNA_Analysis/R_analysis/objects/phyloseq.rds"
)

cat("\nSaved phyloseq object.\n")

