#Step 1. Load the original phyloseq object

library(phyloseq)

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

ps <- readRDS(
  file.path(
    object_dir,
    "phyloseq.rds"
  )
)

#Step 2. Remove non-bacterial taxa
ps <- subset_taxa(
  ps,
  Kingdom == "d__Bacteria"
)

ps <- prune_taxa(
  taxa_sums(ps) > 0,
  ps
)

#Step 3. Check sequencing depths
sample_sums(ps)
summary(sample_sums(ps))


#---------------------------------------------------------
# Rarefy
#---------------------------------------------------------

set.seed(123)

ps.rarefied <- rarefy_even_depth(
  ps,
  sample.size = 38000,
  rngseed = 123,
  replace = FALSE,
  trimOTUs = TRUE,
  verbose = TRUE
)

#---------------------------------------------------------
# Save
#---------------------------------------------------------

saveRDS(
  ps.rarefied,
  file.path(
    object_dir,
    "phyloseq_rarefied.rds"
  )
)

cat("\n")
cat("Rarefied phyloseq object saved successfully.\n")
cat("Samples retained:", nsamples(ps.rarefied), "\n")
cat("ASVs retained:", ntaxa(ps.rarefied), "\n")
cat("Rarefaction depth:", min(sample_sums(ps.rarefied)), "reads\n")
