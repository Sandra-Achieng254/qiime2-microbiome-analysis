# ============================================================
# UNWEIGHTED UNIFRAC BETA DIVERSITY ANALYSIS
# Publication-ready script
# ============================================================

rm(list = ls())

library(phyloseq)
library(vegan)
library(ape)
library(ggplot2)
library(ggpubr)
library(ggtext)
library(dplyr)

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
# Load phyloseq object
# ------------------------------------------------------------

ps <- readRDS(
  file.path(
    object_dir,
    "phyloseq_rarefied.rds"
  )
)

# ------------------------------------------------------------
# Keep bacteria only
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
# Metadata
# ------------------------------------------------------------

meta <- data.frame(sample_data(ps))

meta$Species <- factor(
  meta$Species,
  levels = c(
    "Ae_simpsoni",
    "Ae_metallicus",
    "Ae_aegypti"
  ),
  labels = c(
    "<i>Ae. simpsoni</i>",
    "<i>Ae. metallicus</i>",
    "<i>Ae. aegypti</i>"
  )
)

# ------------------------------------------------------------
# Unweighted UniFrac distance
# ------------------------------------------------------------

unifrac <- phyloseq::distance(
  ps,
  method = "unifrac",
  weighted = FALSE
)

# ------------------------------------------------------------
# PCoA
# ------------------------------------------------------------

ord <- ape::pcoa(unifrac)

variance <- round(
  100 * ord$values$Relative_eig[1:2],
  2
)

scores <- data.frame(
  Sample = rownames(ord$vectors),
  PCoA1 = ord$vectors[,1],
  PCoA2 = ord$vectors[,2]
)

meta$Sample <- rownames(meta)

plot.df <- left_join(
  scores,
  meta,
  by = "Sample"
)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  plot.df,
  aes(
    PCoA1,
    PCoA2,
    colour = Species
  )
) +
  
  stat_ellipse(
    aes(fill = Species),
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
# PERMANOVA
# ============================================================

set.seed(123)

permanova <- adonis2(
  unifrac ~ Species,
  data = meta,
  permutations = 9999
)

cat("\n=============================================\n")
cat("PERMANOVA\n")
cat("=============================================\n\n")

print(permanova)

# ============================================================
# Pairwise PERMANOVA
# ============================================================

cat("\n=============================================\n")
cat("Pairwise PERMANOVA (BH adjusted)\n")
cat("=============================================\n\n")

groups <- levels(meta$Species)

comparisons <- combn(groups, 2)

results <- data.frame()

for(i in 1:ncol(comparisons)){
  
  spp <- comparisons[,i]
  
  keep <- meta$Species %in% spp
  
  meta_sub <- meta[keep,,drop=FALSE]
  
  ps_sub <- prune_samples(
    keep,
    ps
  )
  
  uni_sub <- phyloseq::distance(
    ps_sub,
    method = "unifrac",
    weighted = FALSE
  )
  
  ad <- adonis2(
    uni_sub ~ Species,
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

results$Significance <- case_when(
  results$P_adj <= 0.0001 ~ "****",
  results$P_adj <= 0.001 ~ "***",
  results$P_adj <= 0.01 ~ "**",
  results$P_adj <= 0.05 ~ "*",
  TRUE ~ "ns"
)

print(results)

# ============================================================
# PERMDISP
# ============================================================

dispersion <- betadisper(
  unifrac,
  meta$Species
)

cat("\n=============================================\n")
cat("Homogeneity of dispersion\n")
cat("=============================================\n\n")

print(anova(dispersion))

cat("\n")

permdisp <- permutest(
  dispersion,
  permutations = 9999
)

print(permdisp)

cat("\n")

cat("=============================================\n")
cat("Pairwise PERMDISP\n")
cat("=============================================\n\n")

print(
  TukeyHSD(dispersion)
)

# ============================================================
# Distance to centroid
# ============================================================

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

cat("\n=============================================\n")
cat("Distance to centroid\n")
cat("=============================================\n\n")

print(summary_stats, n = Inf)

