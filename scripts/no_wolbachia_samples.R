# ============================================================
# Samples with NO Wolbachia detected by 16S sequencing
# ============================================================

library(phyloseq)
library(tidyverse)

# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

# ------------------------------------------------------------
# Load phyloseq object
# ------------------------------------------------------------

ps <- readRDS(
  file.path(
    object_dir,
    "phyloseq.rds"
  )
)

# ------------------------------------------------------------
# Keep bacterial taxa only
# ------------------------------------------------------------

ps <- subset_taxa(
  ps,
  Kingdom == "d__Bacteria"
)

ps <- prune_taxa(
  taxa_sums(ps) > 0,
  ps
)

# ------------------------------------------------------------
# Convert to relative abundance
# ------------------------------------------------------------

ps.rel <- transform_sample_counts(
  ps,
  function(x) x / sum(x)
)

# ------------------------------------------------------------
# Create table containing ALL samples
# ------------------------------------------------------------

all_samples <- data.frame(
  Sample = sample_names(ps.rel),
  Mosquito = sample_data(ps.rel)$Species
)

# ------------------------------------------------------------
# Extract Wolbachia only
# ------------------------------------------------------------

ps.wol <- subset_taxa(
  ps.rel,
  Genus == "g__Wolbachia"
)

wol <- psmelt(ps.wol)

wol <- wol %>%
  rename(
    Mosquito = sample_Species
  ) %>%
  group_by(
    Sample,
    Mosquito
  ) %>%
  summarise(
    Wolbachia_RA = sum(Abundance),
    .groups = "drop"
  )

# ------------------------------------------------------------
# Join with all samples
# Samples with no Wolbachia become zero
# ------------------------------------------------------------

wol_all <- all_samples %>%
  left_join(
    wol,
    by = c("Sample", "Mosquito")
  ) %>%
  mutate(
    Wolbachia_RA = tidyr::replace_na(
      Wolbachia_RA,
      0
    )
  )

# ------------------------------------------------------------
# Samples without Wolbachia
# ------------------------------------------------------------

no_wol <- wol_all %>%
  filter(
    Wolbachia_RA == 0
  )

# ------------------------------------------------------------
# Print complete table
# ------------------------------------------------------------

cat("\n")
cat("=====================================================\n")
cat("Samples with NO Wolbachia detected by 16S sequencing\n")
cat("=====================================================\n\n")

print(no_wol)

# ------------------------------------------------------------
# Group sample IDs by mosquito species
# ------------------------------------------------------------

cat("\n")
cat("=====================================================\n")
cat("Sample IDs grouped by mosquito species\n")
cat("=====================================================\n\n")

no_wol %>%
  arrange(
    Mosquito,
    Sample
  ) %>%
  group_by(Mosquito) %>%
  summarise(
    Number_of_samples = n(),
    Sample_IDs = paste(
      Sample,
      collapse = ", "
    ),
    .groups = "drop"
  ) %>%
  print(n = Inf)



sample_variables(ps)
class(no_wol)

str(no_wol)

head(no_wol)

table(sample_data(ps)$Species)
