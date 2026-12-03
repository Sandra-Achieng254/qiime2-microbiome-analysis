# ============================================================
# 4.2.7 DIFFERENTIAL ABUNDANCE ANALYSIS
# ============================================================

# 1. Load packages
library(phyloseq)
library(ANCOMBC)
library(tidyverse)
library(microbiome)
# ------------------------------------------------------------
# 2. Set directories
# ------------------------------------------------------------

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

# ------------------------------------------------------------
# 3. Load the already-filtered phyloseq object
# ------------------------------------------------------------

physeq <- readRDS(
  file.path(object_dir, "phyloseq.rds")
)

cat("\n========================================\n")
cat("PHYLOSEQ OBJECT\n")
cat("========================================\n")
print(physeq)

# ------------------------------------------------------------
# 4. Check species composition
# ------------------------------------------------------------

cat("\n========================================\n")
cat("SAMPLE NUMBERS BY SPECIES\n")
cat("========================================\n")

print(table(sample_data(physeq)$Species))

# ------------------------------------------------------------
# 5. Aggregate ASVs to Genus level
# ------------------------------------------------------------

physeq_genus <- tax_glom(
  physeq,
  taxrank = "Genus",
  NArm = FALSE
)

cat("\n========================================\n")
cat("GENUS-LEVEL PHYLOSEQ OBJECT\n")
cat("========================================\n")
print(physeq_genus)

# ------------------------------------------------------------
# 6. Check number of genera
# ------------------------------------------------------------

cat("\nNumber of genera/features:", ntaxa(physeq_genus), "\n")

# ------------------------------------------------------------
# 7. Run ANCOM-BC2
# ------------------------------------------------------------

cat("\n========================================\n")
cat("RUNNING ANCOM-BC2\n")
cat("========================================\n")

da_genus <- ancombc2(
  data = physeq_genus,
  assay_name = "counts",
  tax_level = "Genus",
  fix_formula = "Species",
  rand_formula = NULL,
  p_adj_method = "BH",
  pseudo = TRUE,
  pseudo_sens = TRUE,
  prv_cut = 0,
  lib_cut = 0,
  s0_perc = 0.05,
  group = "Species",
  struc_zero = TRUE,
  neg_lb = TRUE,
  alpha = 0.05,
  n_cl = 1,
  verbose = TRUE
)

# ------------------------------------------------------------
# 8. Extract DA results
# ------------------------------------------------------------

da_results <- da_genus$res

# ------------------------------------------------------------
# 9. PRINT ALL DA RESULTS TO CONSOLE
# ------------------------------------------------------------

cat("\n========================================\n")
cat("DIFFERENTIAL ABUNDANCE RESULTS\n")
cat("========================================\n")

print(da_results)

# ------------------------------------------------------------
# 10. Display only statistically significant taxa
# ------------------------------------------------------------

cat("\n========================================\n")
cat("SIGNIFICANT DIFFERENTIALLY ABUNDANT TAXA\n")
cat("Adjusted P < 0.05\n")
cat("========================================\n")

# Identify columns containing adjusted p-values
q_cols <- grep("^q_", colnames(da_results), value = TRUE)

for (qcol in q_cols) {
  
  sig <- da_results %>%
    filter(.data[[qcol]] < 0.05)
  
  cat("\n----------------------------------------\n")
  cat("Comparison:", qcol, "\n")
  cat("----------------------------------------\n")
  
  if (nrow(sig) == 0) {
    cat("No significant taxa detected.\n")
  } else {
    print(sig)
  }
}

# ------------------------------------------------------------
# 11. Display effect sizes (log fold changes)
# ------------------------------------------------------------

cat("\n========================================\n")
cat("EFFECT SIZES (LOG FOLD CHANGES)\n")
cat("========================================\n")

lfc_cols <- grep("^lfc_", colnames(da_results), value = TRUE)

print(
  da_results %>%
    select(any_of(c("taxon", lfc_cols)))
)

# ------------------------------------------------------------
# 12. Identify Wolbachia\n
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WOLBACHIA RESULTS\n")
cat("========================================\n")

tax_df <- as.data.frame(tax_table(physeq_genus))

wolbachia_taxa <- rownames(
  tax_df[
    grep(
      "Wolbachia",
      tax_df$Genus,
      ignore.case = TRUE
    ),
    ,
    drop = FALSE
  ]
)

if (length(wolbachia_taxa) == 0) {
  
  cat("Wolbachia was not detected at the Genus level.\n")
  
} else {
  
  cat("Wolbachia detected.\n\n")
  
  print(
    da_results[
      rownames(da_results) %in% wolbachia_taxa,
      ,
      drop = FALSE
    ]
  )
}

cat("\n========================================\n")
cat("DA ANALYSIS COMPLETE\n")
cat("========================================\n")

# ============================================================
# 4.2.7 DA RESULTS — CLEAN EXTRACTION
# ============================================================

# ------------------------------------------------------------
# 1. Overall ANCOM-BC2 results
# ------------------------------------------------------------

da_results <- da_genus$res

# ------------------------------------------------------------
# 2. Show significant taxa for each species comparison
#    using adjusted P < 0.05
# ------------------------------------------------------------

cat("\n========================================\n")
cat("SIGNIFICANT TAXA: Ae. metallicus vs Ae. aegypti\n")
cat("========================================\n")

sig_metallicus <- da_results %>%
  filter(q_SpeciesAe_metallicus < 0.05) %>%
  select(
    taxon,
    lfc_SpeciesAe_metallicus,
    q_SpeciesAe_metallicus,
    diff_SpeciesAe_metallicus,
    diff_robust_SpeciesAe_metallicus
  ) %>%
  arrange(q_SpeciesAe_metallicus)

print(sig_metallicus)


cat("\n========================================\n")
cat("SIGNIFICANT TAXA: Ae. simpsoni vs Ae. aegypti\n")
cat("========================================\n")

sig_simpsoni <- da_results %>%
  filter(q_SpeciesAe_simpsoni < 0.05) %>%
  select(
    taxon,
    lfc_SpeciesAe_simpsoni,
    q_SpeciesAe_simpsoni,
    diff_SpeciesAe_simpsoni,
    diff_robust_SpeciesAe_simpsoni
  ) %>%
  arrange(q_SpeciesAe_simpsoni)

print(sig_simpsoni)


# ------------------------------------------------------------
# 3. Wolbachia specifically
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WOLBACHIA DIFFERENTIAL ABUNDANCE\n")
cat("========================================\n")

wolbachia_result <- da_results %>%
  filter(grepl("Wolbachia", taxon, ignore.case = TRUE)) %>%
  select(
    taxon,
    lfc_SpeciesAe_metallicus,
    q_SpeciesAe_metallicus,
    lfc_SpeciesAe_simpsoni,
    q_SpeciesAe_simpsoni,
    diff_SpeciesAe_metallicus,
    diff_SpeciesAe_simpsoni,
    diff_robust_SpeciesAe_metallicus,
    diff_robust_SpeciesAe_simpsoni
  )

print(wolbachia_result)

# ============================================================
# PAIRWISE DA: Ae. metallicus vs Ae. simpsoni
# ============================================================

phy_metal_simpsoni <- subset_samples(
  physeq_genus,
  Species %in% c("Ae_metallicus", "Ae_simpsoni")
)

phy_metal_simpsoni <- prune_samples(
  sample_sums(phy_metal_simpsoni) > 0,
  phy_metal_simpsoni
)

sample_data(phy_metal_simpsoni)$Species <- factor(
  sample_data(phy_metal_simpsoni)$Species
)

sample_data(phy_metal_simpsoni)$Species <- relevel(
  sample_data(phy_metal_simpsoni)$Species,
  ref = "Ae_simpsoni"
)

# Make Ae. simpsoni the reference
sample_data(phy_metal_simpsoni)$Species <- relevel(
  sample_data(phy_metal_simpsoni)$Species,
  ref = "Ae_simpsoni"
)

da_metal_simpsoni <- ancombc2(
  data = phy_metal_simpsoni,
  assay_name = "counts",
  tax_level = "Genus",
  fix_formula = "Species",
  rand_formula = NULL,
  p_adj_method = "BH",
  pseudo = TRUE,
  pseudo_sens = TRUE,
  prv_cut = 0,
  lib_cut = 0,
  s0_perc = 0.05,
  group = "Species",
  struc_zero = TRUE,
  neg_lb = TRUE,
  alpha = 0.05,
  n_cl = 1,
  verbose = TRUE
)

# Extract results
da_metal_simpsoni_results <- da_metal_simpsoni$res

# Print clean results
cat("\n========================================\n")
cat("Ae. metallicus vs Ae. simpsoni\n")
cat("========================================\n")

print(
  da_metal_simpsoni_results %>%
    select(
      taxon,
      lfc_SpeciesAe_metallicus,
      q_SpeciesAe_metallicus,
      diff_SpeciesAe_metallicus,
      diff_robust_SpeciesAe_metallicus
    ) %>%
    arrange(q_SpeciesAe_metallicus)
)

# Significant taxa
cat("\n========================================\n")
cat("SIGNIFICANT TAXA\n")
cat("========================================\n")

sig_metal_simpsoni <- da_metal_simpsoni_results %>%
  filter(q_SpeciesAe_metallicus < 0.05) %>%
  select(
    taxon,
    lfc_SpeciesAe_metallicus,
    q_SpeciesAe_metallicus,
    diff_SpeciesAe_metallicus,
    diff_robust_SpeciesAe_metallicus
  ) %>%
  arrange(q_SpeciesAe_metallicus)

print(sig_metal_simpsoni)

# Wolbachia
cat("\n========================================\n")
cat("WOLBACHIA: Ae. metallicus vs Ae. simpsoni\n")
cat("========================================\n")

print(
  da_metal_simpsoni_results %>%
    filter(grepl("Wolbachia", taxon, ignore.case = TRUE)) %>%
    select(
      taxon,
      lfc_SpeciesAe_metallicus,
      q_SpeciesAe_metallicus,
      diff_SpeciesAe_metallicus,
      diff_robust_SpeciesAe_metallicus
    )
)

#major taxa driving species-level microbiome differences
sig_metal_simpsoni <- da_metal_simpsoni_results %>%
  filter(q_SpeciesAe_metallicus < 0.05) %>%
  select(
    taxon,
    lfc_SpeciesAe_metallicus,
    q_SpeciesAe_metallicus,
    diff_SpeciesAe_metallicus,
    diff_robust_SpeciesAe_metallicus
  ) %>%
  arrange(q_SpeciesAe_metallicus)

print(sig_metal_simpsoni)

# Significant taxa: Ae. metallicus vs Ae. aegypti
sig_metallicus <- da_genus$res %>%
  filter(
    q_SpeciesAe_metallicus < 0.05,
    diff_robust_SpeciesAe_metallicus == TRUE
  ) %>%
  mutate(
    Direction = ifelse(
      lfc_SpeciesAe_metallicus > 0,
      "Higher in Ae. metallicus",
      "Higher in Ae. aegypti"
    )
  ) %>%
  select(
    taxon,
    lfc_SpeciesAe_metallicus,
    q_SpeciesAe_metallicus,
    Direction
  ) %>%
  arrange(q_SpeciesAe_metallicus)

print(sig_metallicus)

# Significant taxa: Ae. simpsoni vs Ae. aegypti
sig_simpsoni <- da_genus$res %>%
  filter(
    q_SpeciesAe_simpsoni < 0.05,
    diff_robust_SpeciesAe_simpsoni == TRUE
  ) %>%
  mutate(
    Direction = ifelse(
      lfc_SpeciesAe_simpsoni > 0,
      "Higher in Ae. simpsoni",
      "Higher in Ae. aegypti"
    )
  ) %>%
  select(
    taxon,
    lfc_SpeciesAe_simpsoni,
    q_SpeciesAe_simpsoni,
    Direction
  ) %>%
  arrange(q_SpeciesAe_simpsoni)

print(sig_simpsoni)
