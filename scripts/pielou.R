# ============================================================
# FIGURE
# Alpha diversity - Pielou's Evenness
# ============================================================

rm(list = ls())

library(phyloseq)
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
# Calculate alpha diversity
# ------------------------------------------------------------

alpha <- estimate_richness(
  ps,
  measures = c("Observed","Shannon")
)

# Calculate Pielou's evenness
alpha$Pielou <- alpha$Shannon / log(alpha$Observed)

alpha$Sample <- rownames(alpha)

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
cat("Pielou's Evenness by mosquito species\n")
cat("=====================================================\n")

summary_stats <- alpha %>%
  group_by(Mosquito) %>%
  summarise(
    N = n(),
    Mean = round(mean(Pielou),3),
    SD = round(sd(Pielou),3),
    Median = round(median(Pielou),3),
    IQR = round(IQR(Pielou),3),
    Minimum = round(min(Pielou),3),
    Maximum = round(max(Pielou),3),
    .groups = "drop"
  )

print(summary_stats,n=Inf)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Kruskal-Wallis
# ------------------------------------------------------------

kw <- kruskal_test(
  alpha,
  Pielou ~ Mosquito
)

cat("\n")
cat("=====================================================\n")
cat("Kruskal-Wallis test\n")
cat("=====================================================\n")

print(kw)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Dunn test
# ------------------------------------------------------------

dunn <- dunn_test(
  alpha,
  Pielou ~ Mosquito,
  p.adjust.method = "BH"
)

cat("\n")
cat("=====================================================\n")
cat("Dunn post hoc test\n")
cat("=====================================================\n")

print(dunn,n=Inf)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Effect size
# ------------------------------------------------------------

effect <- kruskal_effsize(
  alpha,
  Pielou ~ Mosquito
)

cat("\n")
cat("=====================================================\n")
cat("Effect size\n")
cat("=====================================================\n")

print(effect)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Significance brackets
# ------------------------------------------------------------

max_y <- max(alpha$Pielou)

stat.test <- dunn %>%
  mutate(
    y.position = seq(
      max_y + 0.02,
      max_y + 0.08,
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
    y = Pielou,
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
      "#4DAF4A",
      "#377EB8",
      "#E41A1C"
    )
  ) +
  
  labs(
    x = "",
    y = "Pielou's evenness"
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
