#!/usr/bin/env Rscript

###############################################################
# 10_decontam.R — CORRECTED VERSION
###############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(decontam)
  library(tidyverse)
  library(ggplot2)
})

cat("\n=========================================\n")
cat("Running decontam (Prevalence Method)\n")
cat("=========================================\n\n")

# ── Input files ───────────────────────────────────────────
feature_table_file <- "~/16s_RNA_Analysis/decontam/feature-table.tsv"
metadata_file      <- "~/16s_RNA_Analysis/metadata/midgut_metadata.tsv"
 
# ── Read feature table ────────────────────────────────────
cat("Reading feature table...\n")

otu <- read.delim(
  feature_table_file,
  skip = 1,
  row.names = 1,
  check.names = FALSE
)

otu <- otu[rownames(otu) != "taxonomy", ]
otu <- otu[, !colnames(otu) %in% c("taxonomy", "Taxon", 
                                     "Consensus.Lineage")]
otu <- as.matrix(otu)
storage.mode(otu) <- "numeric"

# ── Read metadata ─────────────────────────────────────────
cat("Reading metadata...\n")

metadata <- read.delim(
  metadata_file,
  check.names = FALSE
)

# Check what the first column looks like
cat("First column name:", colnames(metadata)[1], "\n")
cat("First few values:", head(metadata[,1]), "\n")

# Set row names manually from first column
rownames(metadata) <- metadata[, 1]

# Check if names now match
cat("\nDo names match?\n")
cat("Common samples:", 
    length(intersect(colnames(otu), rownames(metadata))), "\n")
# Verify Species column values
cat("\nUnique values in Species column:\n")
print(unique(metadata$Species))

# ── Match sample order ────────────────────────────────────
common.samples <- intersect(colnames(otu), rownames(metadata))
otu      <- otu[, common.samples]
metadata <- metadata[common.samples, ]

# ── Create phyloseq object ────────────────────────────────
ps <- phyloseq(
  otu_table(otu, taxa_are_rows = TRUE),
  sample_data(metadata)
)

# ── Identify negative controls ────────────────────────────
sample_data(ps)$is.neg <-
  sample_data(ps)$Species == "Negative_control"

cat("\nNegative controls detected:\n")
print(table(sample_data(ps)$is.neg))

# ── Inspect blanks BEFORE decontam ───────────────────────
cat("\n=== Blank sample inspection ===\n")

blank_ps <- subset_samples(ps, is.neg == TRUE)
real_ps  <- subset_samples(ps, is.neg == FALSE)

cat("Reads in blanks:\n")
print(sample_sums(blank_ps))

cat("\nASVs detected in blanks:",
    sum(taxa_sums(blank_ps) > 0), "\n")

cat("ASVs in real samples:",
    sum(taxa_sums(real_ps) > 0), "\n")

cat("ASVs shared between blanks and real samples:",
    length(intersect(
      taxa_names(blank_ps)[taxa_sums(blank_ps) > 0],
      taxa_names(real_ps)[taxa_sums(real_ps) > 0]
    )), "\n")

# ── Run decontam ──────────────────────────────────────────
cat("\nRunning prevalence-based contaminant detection...\n")

contam <- isContaminant(
  ps,
  method    = "prevalence",
  neg       = "is.neg",
  threshold = 0.1
)

# ── Visualise decontam scores ─────────────────────────────
results <- data.frame(
  ASV         = rownames(contam),
  contaminant = contam$contaminant,
  p           = contam$p
)

p_hist <- ggplot(results, aes(x = p, fill = contaminant)) +
  geom_histogram(bins = 30, colour = "white", linewidth = 0.3) +
  scale_fill_manual(
    values = c("FALSE" = "#2CA02C", "TRUE" = "#E41A1C"),
    labels = c("Non-contaminant", "Contaminant"),
    name   = ""
  ) +
  geom_vline(xintercept = 0.1, linetype = "dashed",
             colour = "grey40") +
  labs(
    title    = "Decontam prevalence scores",
    subtitle = paste0("Threshold = 0.1 | Contaminants = ",
                      sum(results$contaminant),
                      " | Non-contaminants = ",
                      sum(!results$contaminant)),
    x = "Decontam score (p)",
    y = "Number of ASVs"
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(
  "~/16s_RNA_Analysis/decontam/decontam_scores_histogram.png",
  p_hist,
  width = 8, height = 5, dpi = 300
)

# ── Save results ──────────────────────────────────────────
write.table(
  results,
  "~/16s_RNA_Analysis/decontam/decontam_results.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

contaminants <- results %>% filter(contaminant)

write.table(
  contaminants,
  "~/16s_RNA_Analysis/decontam/contaminant_ASVs.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ── Remove contaminants AND blank samples ─────────────────
cat("Removing contaminants...\n")

ps.clean <- prune_taxa(!contam$contaminant, ps)

# FIX: Remove blank samples
ps.clean <- subset_samples(ps.clean, is.neg == FALSE)

# FIX: Remove zero-count ASVs after blank removal
ps.clean <- prune_taxa(taxa_sums(ps.clean) > 0, ps.clean)

# Save clean feature table
clean_table <- as.data.frame(otu_table(ps.clean))

write.table(
  clean_table,
  "~/16s_RNA_Analysis/decontam/feature-table_decontam.tsv",
  sep = "\t", quote = FALSE, col.names = NA
)

# ── Summary ───────────────────────────────────────────────
summary_file <- "~/16s_RNA_Analysis/decontam/decontam_summary.txt"

sink(summary_file)
cat("=====================================\n")
cat("decontam summary\n")
cat("=====================================\n\n")
cat("Method: prevalence\n")
cat("Threshold: 0.1\n\n")
cat("Original ASVs:          ", ntaxa(ps), "\n")
cat("Contaminants removed:   ", sum(contam$contaminant), "\n")
cat("Remaining ASVs:         ", ntaxa(ps.clean), "\n\n")
cat("Original samples:       ", nsamples(ps), "\n")
cat("Blank samples removed:  ", sum(sample_data(ps)$is.neg), "\n")
cat("Remaining samples:      ", nsamples(ps.clean), "\n")
sink()

cat("\n=========================================\n")
cat("decontam completed successfully!\n")
cat("=========================================\n\n")
cat("Outputs:\n")
cat("  decontam_results.tsv\n")
cat("  contaminant_ASVs.tsv\n")
cat("  feature-table_decontam.tsv\n")
cat("  decontam_summary.txt\n")
cat("  decontam_scores_histogram.png\n\n")
