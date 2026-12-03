phy_tree(ps)

# ============================================================
# FIGURE
# Alpha diversity - Faith's Phylogenetic Diversity
# ============================================================

rm(list = ls())

install.packages("picante")

library(phyloseq)
library(picante)
library(tidyverse)
library(ggpubr)
library(rstatix)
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
# Calculate Faith's PD
# ------------------------------------------------------------

otu <- as(otu_table(ps), "matrix")

if(taxa_are_rows(ps)){
  otu <- t(otu)
}

faith <- pd(
  otu,
  phy_tree(ps),
  include.root = FALSE
)

alpha <- data.frame(
  Sample = rownames(faith),
  FaithPD = faith$PD
)

# ------------------------------------------------------------
# Add metadata
# ------------------------------------------------------------

meta <- data.frame(sample_data(ps))

meta$Sample <- rownames(meta)

alpha <- left_join(
  alpha,
  meta,
  by = "Sample"
)

alpha <- alpha %>%
  rename(
    Mosquito = Species
  )

# ------------------------------------------------------------
# Species order
# ------------------------------------------------------------

alpha$Mosquito <- factor(
  alpha$Mosquito,
  levels = c(
    "Ae_simpsoni",
    "Ae_metallicus",
    "Ae_aegypti"
  )
)

levels(alpha$Mosquito) <- c(
  "<i>Ae. simpsoni</i>",
  "<i>Ae. metallicus</i>",
  "<i>Ae. aegypti</i>"
)

# ------------------------------------------------------------
# Descriptive statistics
# ------------------------------------------------------------

cat("\n")
cat("=====================================================\n")
cat("Faith's Phylogenetic Diversity by mosquito species\n")
cat("=====================================================\n")

summary_stats <- alpha %>%
  group_by(Mosquito) %>%
  summarise(
    N = n(),
    Mean = round(mean(FaithPD),2),
    SD = round(sd(FaithPD),2),
    Median = round(median(FaithPD),2),
    IQR = round(IQR(FaithPD),2),
    Minimum = round(min(FaithPD),2),
    Maximum = round(max(FaithPD),2),
    .groups = "drop"
  )

print(summary_stats, n = Inf)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Kruskal-Wallis
# ------------------------------------------------------------

kw <- kruskal_test(
  alpha,
  FaithPD ~ Mosquito
)

cat("\n")
cat("=====================================================\n")
cat("Kruskal-Wallis test\n")
cat("=====================================================\n")

print(kw)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Dunn post hoc test
# ------------------------------------------------------------

dunn <- dunn_test(
  alpha,
  FaithPD ~ Mosquito,
  p.adjust.method = "BH"
)

cat("\n")
cat("=====================================================\n")
cat("Dunn post hoc test\n")
cat("=====================================================\n")

print(dunn, n = Inf)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Effect size
# ------------------------------------------------------------

effect <- kruskal_effsize(
  alpha,
  FaithPD ~ Mosquito
)

cat("\n")
cat("=====================================================\n")
cat("Effect size\n")
cat("=====================================================\n")

print(effect)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Significance labels
# ------------------------------------------------------------

max_y <- max(alpha$FaithPD)

stat.test <- dunn %>%
  mutate(
    y.position = seq(
      max_y + 2,
      max_y + 8,
      length.out = n()
    )
  )

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  alpha,
  aes(
    x = Mosquito,
    y = FaithPD,
    fill = Mosquito
  )
) +
  
  geom_boxplot(
    width = 0.60,
    linewidth = 0.8,
    outlier.shape = NA
  ) +
  
  geom_jitter(
    width = 0.12,
    size = 2.5,
    alpha = 0.85
  ) +
  
  stat_pvalue_manual(
    stat.test,
    label = "p.adj.signif",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    bracket.size = 0.7,
    tip.length = 0.01,
    size = 6
  ) +
  
  scale_fill_manual(
    values = c(
      "#E41A1C",
      "#377EB8",
      "#4DAF4A"
    )
  ) +
  
  labs(
    x = "",
    y = "Faith's Phylogenetic Diversity"
  ) +
  
  theme_classic(base_size = 15) +
  
  theme(
    
    legend.position = "none",
    
    axis.title.y = element_text(
      face = "bold",
      size = 18
    ),
    
    axis.text.x = ggtext::element_markdown(
      face = "italic",
      size = 14
    ),
    
    axis.text.y = element_text(
      size = 13
    ),
    
    axis.ticks = element_line(
      linewidth = 0.7
    ),
    
    axis.line = element_line(
      linewidth = 0.8
    )
    
  )

print(p)

