# ============================================================
# 4.2.7 Differential Abundance
# Sensitivity Analysis: ANCOM-BC2 excluding Wolbachia
# ============================================================

# ------------------------------------------------------------
# 0. Load packages
# ------------------------------------------------------------

library(phyloseq)
library(ANCOMBC)
library(dplyr)
library(microbiome)
# ------------------------------------------------------------
# 1. Confirm the original genus-level dataset
# ------------------------------------------------------------

cat("\n============================================\n")
cat("ORIGINAL GENUS-LEVEL DATASET\n")
cat("============================================\n")

cat("Number of taxa:", ntaxa(physeq_genus), "\n")
cat("Number of samples:", nsamples(physeq_genus), "\n")

# Check whether Wolbachia is present
cat("\nWolbachia present:",
    "g__Wolbachia" %in% as.character(tax_table(physeq_genus)[, "Genus"]),
    "\n")


# ------------------------------------------------------------
# 2. Remove Wolbachia
# ------------------------------------------------------------

physeq_genus_no_wolbachia <- subset_taxa(
  physeq_genus,
  Genus != "g__Wolbachia"
)

# Remove empty taxa, if any
physeq_genus_no_wolbachia <- prune_taxa(
  taxa_sums(physeq_genus_no_wolbachia) > 0,
  physeq_genus_no_wolbachia
)

cat("\n============================================\n")
cat("DATASET WITHOUT WOLBACHIA\n")
cat("============================================\n")

cat("Number of taxa:", ntaxa(physeq_genus_no_wolbachia), "\n")
cat("Number of samples:", nsamples(physeq_genus_no_wolbachia), "\n")

cat("\nWolbachia still present:",
    "g__Wolbachia" %in%
      as.character(tax_table(physeq_genus_no_wolbachia)[, "Genus"]),
    "\n")


# ------------------------------------------------------------
# 3. Run ANCOM-BC2 without Wolbachia
# ------------------------------------------------------------

cat("\n============================================\n")
cat("RUNNING ANCOM-BC2 WITHOUT WOLBACHIA\n")
cat("============================================\n")

da_genus_no_wolbachia <- ancombc2(
  data = physeq_genus_no_wolbachia,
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

cat("\nANCOM-BC2 completed.\n")


# ------------------------------------------------------------
# 4. Extract ANCOM-BC2 results
# ------------------------------------------------------------

da_no_wolbachia_results <- da_genus_no_wolbachia$res


# ------------------------------------------------------------
# 5. Check the result columns
# ------------------------------------------------------------

cat("\n============================================\n")
cat("RESULT COLUMNS\n")
cat("============================================\n")

print(colnames(da_no_wolbachia_results))


# ------------------------------------------------------------
# 6. Ae. metallicus vs Ae. aegypti
# ------------------------------------------------------------

sig_metal_no_wolbachia <- da_no_wolbachia_results %>%
  filter(
    q_SpeciesAe_metallicus < 0.05,
    diff_robust_SpeciesAe_metallicus == TRUE
  ) %>%
  select(
    taxon,
    lfc_SpeciesAe_metallicus,
    q_SpeciesAe_metallicus,
    diff_SpeciesAe_metallicus,
    diff_robust_SpeciesAe_metallicus
  ) %>%
  arrange(q_SpeciesAe_metallicus)

cat("\n============================================\n")
cat("AE. METALLICUS vs AE. AEGYPTI\n")
cat("WITHOUT WOLBACHIA\n")
cat("============================================\n")

print(sig_metal_no_wolbachia)

cat("\nNumber of significant genera:",
    nrow(sig_metal_no_wolbachia),
    "\n")


# ------------------------------------------------------------
# 7. Ae. simpsoni vs Ae. aegypti
# ------------------------------------------------------------

sig_simpsoni_no_wolbachia <- da_no_wolbachia_results %>%
  filter(
    q_SpeciesAe_simpsoni < 0.05,
    diff_robust_SpeciesAe_simpsoni == TRUE
  ) %>%
  select(
    taxon,
    lfc_SpeciesAe_simpsoni,
    q_SpeciesAe_simpsoni,
    diff_SpeciesAe_simpsoni,
    diff_robust_SpeciesAe_simpsoni
  ) %>%
  arrange(q_SpeciesAe_simpsoni)

cat("\n============================================\n")
cat("AE. SIMPSONI vs AE. AEGYPTI\n")
cat("WITHOUT WOLBACHIA\n")
cat("============================================\n")

print(sig_simpsoni_no_wolbachia)

cat("\nNumber of significant genera:",
    nrow(sig_simpsoni_no_wolbachia),
    "\n")


# ------------------------------------------------------------
# 8. Create native-species dataset
#    Ae. metallicus vs Ae. simpsoni
# ------------------------------------------------------------

phy_metal_simpsoni_no_wolbachia <- subset_samples(
  physeq_genus_no_wolbachia,
  Species %in% c("Ae_metallicus", "Ae_simpsoni")
)

# Remove taxa absent after subsetting
phy_metal_simpsoni_no_wolbachia <- prune_taxa(
  taxa_sums(phy_metal_simpsoni_no_wolbachia) > 0,
  phy_metal_simpsoni_no_wolbachia
)

# Make Species a factor
sample_data(
  phy_metal_simpsoni_no_wolbachia
)$Species <- factor(
  sample_data(
    phy_metal_simpsoni_no_wolbachia
  )$Species
)

# Set Ae. simpsoni as reference
sample_data(
  phy_metal_simpsoni_no_wolbachia
)$Species <- relevel(
  sample_data(
    phy_metal_simpsoni_no_wolbachia
  )$Species,
  ref = "Ae_simpsoni"
)


# ------------------------------------------------------------
# 9. Run pairwise ANCOM-BC2
#    Ae. metallicus vs Ae. simpsoni
# ------------------------------------------------------------

cat("\n============================================\n")
cat("RUNNING NATIVE-SPECIES COMPARISON\n")
cat("AE. METALLICUS vs AE. SIMPSONI\n")
cat("WITHOUT WOLBACHIA\n")
cat("============================================\n")

da_metal_simpsoni_no_wolbachia <- ancombc2(
  data = phy_metal_simpsoni_no_wolbachia,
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

cat("\nNative-species ANCOM-BC2 completed.\n")


# ------------------------------------------------------------
# 10. Extract native-species results
# ------------------------------------------------------------

da_metal_simpsoni_no_wolbachia_results <-
  da_metal_simpsoni_no_wolbachia$res


# ------------------------------------------------------------
# 11. Significant genera: metallicus vs simpsoni
# ------------------------------------------------------------

sig_metal_simpsoni_no_wolbachia <-
  da_metal_simpsoni_no_wolbachia_results %>%
  filter(
    q_SpeciesAe_metallicus < 0.05,
    diff_robust_SpeciesAe_metallicus == TRUE
  ) %>%
  select(
    taxon,
    lfc_SpeciesAe_metallicus,
    q_SpeciesAe_metallicus,
    diff_SpeciesAe_metallicus,
    diff_robust_SpeciesAe_metallicus
  ) %>%
  arrange(q_SpeciesAe_metallicus)

cat("\n============================================\n")
cat("AE. METALLICUS vs AE. SIMPSONI\n")
cat("WITHOUT WOLBACHIA\n")
cat("============================================\n")

print(sig_metal_simpsoni_no_wolbachia)

cat("\nNumber of significant genera:",
    nrow(sig_metal_simpsoni_no_wolbachia),
    "\n")


# ------------------------------------------------------------
# 12. Summary of sensitivity analysis
# ------------------------------------------------------------

cat("\n\n============================================\n")
cat("SENSITIVITY ANALYSIS SUMMARY\n")
cat("============================================\n")

cat(
  "Ae. metallicus vs Ae. aegypti:",
  nrow(sig_metal_no_wolbachia),
  "significant genera\n"
)

cat(
  "Ae. simpsoni vs Ae. aegypti:",
  nrow(sig_simpsoni_no_wolbachia),
  "significant genera\n"
)

cat(
  "Ae. metallicus vs Ae. simpsoni:",
  nrow(sig_metal_simpsoni_no_wolbachia),
  "significant genera\n"
)

# ============================================================
# Compare significant taxa before and after removing Wolbachia
# ============================================================

# Original significant taxa
da_genus_results <- da_genus$res
sig_metal_original <- da_genus_results %>%
  filter(
    q_SpeciesAe_metallicus < 0.05,
    diff_robust_SpeciesAe_metallicus == TRUE
  ) %>%
  pull(taxon)

sig_simpsoni_original <- da_genus_results %>%
  filter(
    q_SpeciesAe_simpsoni < 0.05,
    diff_robust_SpeciesAe_simpsoni == TRUE
  ) %>%
  pull(taxon)


# Significant taxa after removing Wolbachia
sig_metal_no_wolbachia_names <- sig_metal_no_wolbachia %>%
  pull(taxon)

sig_simpsoni_no_wolbachia_names <- sig_simpsoni_no_wolbachia %>%
  pull(taxon)


# ------------------------------------------------------------
# Taxa that remained significant
# ------------------------------------------------------------

metal_shared <- intersect(
  sig_metal_original,
  sig_metal_no_wolbachia_names
)

simpsoni_shared <- intersect(
  sig_simpsoni_original,
  sig_simpsoni_no_wolbachia_names
)


# ------------------------------------------------------------
# Taxa lost after removing Wolbachia
# ------------------------------------------------------------

metal_lost <- setdiff(
  sig_metal_original,
  sig_metal_no_wolbachia_names
)

simpsoni_lost <- setdiff(
  sig_simpsoni_original,
  sig_simpsoni_no_wolbachia_names
)


# ------------------------------------------------------------
# Print results
# ------------------------------------------------------------

cat("\n============================================\n")
cat("AE. METALLICUS vs AE. AEGYPTI\n")
cat("============================================\n")

cat("\nSignificant taxa retained:\n")
print(metal_shared)

cat("\nTaxa no longer significant:\n")
print(metal_lost)


cat("\n============================================\n")
cat("AE. SIMPSONI vs AE. AEGYPTI\n")
cat("============================================\n")

cat("\nSignificant taxa retained:\n")
print(simpsoni_shared)

cat("\nTaxa no longer significant:\n")
print(simpsoni_lost)
