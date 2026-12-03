# ============================================================
# FIGURE
# Beta diversity - Bray-Curtis PCoA
# ============================================================

rm(list = ls())

library(phyloseq)
library(vegan)
library(ape)
library(tidyverse)
library(ggplot2)
library(ggtext)

# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

figure_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/figures"

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# Load rarefied phyloseq object
# ------------------------------------------------------------

ps <- readRDS(
  file.path(
    object_dir,
    "phyloseq_rarefied.rds"
  )
)


# ------------------------------------------------------------
# Remove non-bacterial taxa
# ------------------------------------------------------------

ps <- subset_taxa(
  ps,
  Kingdom == "d__Bacteria"
)

ps <- prune_taxa(
  taxa_sums(ps) > 0,
  ps
)

cat("Samples retained:", nsamples(ps), "\n")
cat("Bacterial ASVs retained:", ntaxa(ps), "\n\n")

# ------------------------------------------------------------
# Bray-Curtis distance matrix
# ------------------------------------------------------------

otu <- as(otu_table(ps), "matrix")

if (taxa_are_rows(ps)) {
  otu <- t(otu)
}

bray <- vegdist(
  otu,
  method = "bray"
)

# ------------------------------------------------------------
# PCoA
# ------------------------------------------------------------

ord <- ape::pcoa(bray)

variance <- round(
  100 *
    ord$values$Relative_eig[1:2],
  2
)

cat("\n")
cat("=====================================================\n")
cat("Percentage variation explained\n")
cat("=====================================================\n\n")

cat("PC1:", variance[1], "%\n")
cat("PC2:", variance[2], "%\n\n")

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Metadata
# ------------------------------------------------------------

meta <- data.frame(sample_data(ps))

meta$Sample <- rownames(meta)

# ------------------------------------------------------------
# Coordinates
# ------------------------------------------------------------

scores <- data.frame(
  Sample = rownames(ord$vectors),
  PC1 = ord$vectors[,1],
  PC2 = ord$vectors[,2]
)

plot.df <- left_join(
  scores,
  meta,
  by = "Sample"
)

plot.df <- plot.df %>%
  rename(
    Mosquito = Species
  )

plot.df$Mosquito <- factor(
  plot.df$Mosquito,
  levels = c(
    "Ae_simpsoni",
    "Ae_metallicus",
    "Ae_aegypti"
  )
)

levels(plot.df$Mosquito) <- c(
  "<i>Ae. simpsoni</i>",
  "<i>Ae. metallicus</i>",
  "<i>Ae. aegypti</i>"
)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  plot.df,
  aes(
    PC1,
    PC2,
    colour = Mosquito
  )
) +
  stat_ellipse(
    aes(fill = Mosquito),
    geom = "polygon",
    type = "norm",
    level = 0.68,
    alpha = 0.15,
    colour = NA
  ) +
  
  geom_point(
    size = 3.5
  ) +
  
  scale_colour_manual(
    values = c(
      "#E41A1C",
      "#377EB8",
      "#4DAF4A"
    )
  ) +
  
  scale_fill_manual(
    values = c(
      "#E41A1C",
      "#377EB8",
      "#4DAF4A"
    )
  ) +
  
  labs(
    x = paste0(
      "PCoA1 (",
      variance[1],
      "%)"
    ),
    y = paste0(
      "PCoA2 (",
      variance[2],
      "%)"
    ),
    colour = NULL,
    fill = NULL
  ) +
  
  coord_equal() +
  
  theme_classic(base_size = 15) +
  
  theme(
    
    legend.position = "right",
    
    legend.text = ggtext::element_markdown(
      size = 13
    ),
    
    axis.title = element_text(
      face = "bold",
      size = 17
    ),
    
    axis.text = element_text(
      size = 13
    ),
    
    axis.line = element_line(
      linewidth = 0.8
    ),
    
    axis.ticks = element_line(
      linewidth = 0.8
    )
    
  )

print(p)

# ============================================================
# BETA DIVERSITY STATISTICS
# Bray-Curtis
# PERMANOVA + PERMDISP
# ============================================================

rm(list = ls())

library(phyloseq)
library(vegan)
library(tidyverse)

# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

# ------------------------------------------------------------
# Load rarefied phyloseq object
# ------------------------------------------------------------

ps <- readRDS(
  file.path(
    object_dir,
    "phyloseq_rarefied.rds"
  )
)

# ------------------------------------------------------------
# Keep only bacteria (recommended)
# ------------------------------------------------------------

ps <- subset_taxa(
  ps,
  Kingdom == "Bacteria"
)

# ------------------------------------------------------------
# Extract ASV table
# ------------------------------------------------------------

otu <- as(otu_table(ps), "matrix")

if (taxa_are_rows(ps)) {
  otu <- t(otu)
}

# ------------------------------------------------------------
# Sample metadata
# ------------------------------------------------------------

meta <- data.frame(sample_data(ps))

meta$Species <- factor(
  meta$Species,
  levels = c(
    "Ae_simpsoni",
    "Ae_metallicus",
    "Ae_aegypti"
  )
)

# ------------------------------------------------------------
# Bray-Curtis distance matrix
# ------------------------------------------------------------

bray <- vegdist(
  otu,
  method = "bray"
)

# ============================================================
# PERMANOVA
# ============================================================

set.seed(123)

permanova <- adonis2(
  bray ~ Species,
  data = meta,
  permutations = 9999
)

cat("\n")
cat("=============================================\n")
cat("PERMANOVA\n")
cat("=============================================\n\n")

print(permanova)

# ============================================================
# Pairwise PERMANOVA
# ============================================================
library(dplyr)


cat("\n")
cat("=============================================\n")
cat("Pairwise PERMANOVA (BH adjusted)\n")
cat("=============================================\n\n")

groups <- levels(meta$Species)

comparisons <- combn(groups, 2)

results <- data.frame()

for(i in 1:ncol(comparisons)){
  
  spp <- comparisons[, i]
  
  keep <- meta$Species %in% spp
  
  meta_sub <- meta[keep, , drop = FALSE]
  
  otu_sub <- otu[keep, ]
  
  bray_sub <- vegdist(
    otu_sub,
    method = "bray"
  )
  
  ad <- adonis2(
    bray_sub ~ Species,
    data = meta_sub,
    permutations = 9999
  )
  
  results <- rbind(
    results,
    data.frame(
      Comparison = paste(spp, collapse = " vs "),
      F = ad$F[1],
      R2 = ad$R2[1],
      P = ad$`Pr(>F)`[1]
    )
  )
}

results$P_adj <- p.adjust(
  results$P,
  method = "BH"
)

results <- results %>%
  mutate(
    Significance = case_when(
      P_adj <= 0.0001 ~ "****",
      P_adj <= 0.001  ~ "***",
      P_adj <= 0.01   ~ "**",
      P_adj <= 0.05   ~ "*",
      TRUE            ~ "ns"
    )
  )

print(results)


# ============================================================
# PERMDISP
# ============================================================

dispersion <- betadisper(
  bray,
  meta$Species
)

cat("=============================================\n")
cat("Homogeneity of dispersion\n")
cat("=============================================\n\n")

anova(dispersion)

cat("\n")

permdisp <- permutest(
  dispersion,
  permutations = 9999
)

print(permdisp)

cat("\n")

# ============================================================
# Pairwise dispersion comparisons
# ============================================================

cat("=============================================\n")
cat("Pairwise PERMDISP\n")
cat("=============================================\n\n")

pairwise <- TukeyHSD(dispersion)

print(pairwise)

cat("\n")

# ============================================================
# Mean distance to centroid
# ============================================================

cat("=============================================\n")
cat("Distance to centroid\n")
cat("=============================================\n\n")

centroids <- data.frame(
  Species = meta$Species,
  Distance = dispersion$distances
)

summary_stats <- centroids %>%
  group_by(Species) %>%
  summarise(
    N = n(),
    Mean = mean(Distance),
    SD = sd(Distance),
    Median = median(Distance),
    IQR = IQR(Distance),
    Minimum = min(Distance),
    Maximum = max(Distance),
    .groups = "drop"
  )

print(summary_stats, n = Inf)

cat("\n")

