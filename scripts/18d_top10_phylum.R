# ============================================================
# FIGURE 1A — Mean phylum-level composition
# Improved version
# ============================================================

rm(list = ls())

library(phyloseq)
library(tidyverse)
library(scales)

# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"
figure_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/figures"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load phyloseq object
# ------------------------------------------------------------

ps <- readRDS(file.path(object_dir, "phyloseq.rds"))

# ------------------------------------------------------------
# Relative abundance transformation
# ------------------------------------------------------------

ps.rel <- transform_sample_counts(ps, function(x) x / sum(x))

# ------------------------------------------------------------
# Collapse to Phylum level
# ------------------------------------------------------------

ps.phylum <- tax_glom(ps.rel, taxrank = "Phylum")

df <- psmelt(ps.phylum)

# ------------------------------------------------------------
# Clean phylum names
# ------------------------------------------------------------

df$Phylum <- gsub("^[a-z]__", "", df$Phylum)
df$Phylum[is.na(df$Phylum) | df$Phylum == ""] <- "Unclassified"

# ------------------------------------------------------------
# Rename species column and fix labels
# ------------------------------------------------------------

df <- df %>%
  rename(Mosquito = sample_Species) %>%
  mutate(
    Mosquito = factor(
      Mosquito,
      levels = c("Ae_simpsoni", "Ae_metallicus", "Ae_aegypti"),
      labels = c("Ae. simpsoni", "Ae. metallicus", "Ae. aegypti")
    )
  )

# ------------------------------------------------------------
# Calculate mean abundance per species per phylum
# FIX: simplified — no unnecessary Sample grouping
# ------------------------------------------------------------

df.mean <- df %>%
  group_by(Mosquito, Phylum, Sample) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  group_by(Mosquito, Phylum) %>%
  summarise(MeanAbundance = mean(Abundance), .groups = "drop")

# ------------------------------------------------------------
# Group phyla < 1% mean abundance across all species as Other
# ------------------------------------------------------------

top.phyla <- df.mean %>%
  group_by(Phylum) %>%
  summarise(Overall = mean(MeanAbundance), .groups = "drop") %>%
  filter(Overall >= 0.01) %>%
  pull(Phylum)

df.mean <- df.mean %>%
  mutate(Phylum = ifelse(Phylum %in% top.phyla, Phylum, "Other")) %>%
  group_by(Mosquito, Phylum) %>%
  summarise(MeanAbundance = sum(MeanAbundance), .groups = "drop")

# ------------------------------------------------------------
# Check which phyla are present
# ------------------------------------------------------------

cat("Phyla in plot:\n")
print(sort(unique(df.mean$Phylum)))

# ------------------------------------------------------------
# Order phyla by overall abundance
# Wolbachia forced to top, Other forced to bottom
# ------------------------------------------------------------

phylum.order <- df.mean %>%
  group_by(Phylum) %>%
  summarise(Total = sum(MeanAbundance), .groups = "drop") %>%
  arrange(desc(Total)) %>%
  pull(Phylum)

# Move Other to bottom of legend (top of stack)
phylum.order <- c(
  setdiff(phylum.order, "Other"),
  "Other"
)

df.mean$Phylum <- factor(df.mean$Phylum, levels = rev(phylum.order))

# ------------------------------------------------------------
# Load colour palette
# FIX: Check for mismatches and warn
# ------------------------------------------------------------

source("//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_input/colours_phylum.R")

# Check which phyla have no colour assigned
missing_cols <- setdiff(levels(df.mean$Phylum), names(phylum_cols))
if (length(missing_cols) > 0) {
  cat("WARNING: These phyla have no colour assigned:\n")
  print(missing_cols)
  # Auto-assign grey for missing
  extra_cols <- setNames(
    rep("grey70", length(missing_cols)),
    missing_cols
  )
  phylum_cols <- c(phylum_cols, extra_cols)
}

# ------------------------------------------------------------
# X-axis italic labels using expression
# ------------------------------------------------------------

x_labels <- c(
  "Ae. simpsoni"   = expression(italic("Ae. simpsoni")),
  "Ae. metallicus" = expression(italic("Ae. metallicus")),
  "Ae. aegypti"    = expression(italic("Ae. aegypti"))
)

# ------------------------------------------------------------
# Plot
# FIX: Added missing + after scale_fill_manual
# ------------------------------------------------------------

p <- ggplot(
  df.mean,
  aes(x = Mosquito, y = MeanAbundance, fill = Phylum)
) +
  
  geom_col(width = 0.65, colour = "white", linewidth = 0.3) +
  
  scale_fill_manual(values = phylum_cols) +
  
  scale_y_continuous(
    labels = percent,
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    limits = c(0, 1.001),
    expand = c(0, 0)
  ) +
  
  scale_x_discrete(labels = x_labels) +
  
  labs(
    x    = NULL,
    y    = "Relative abundance (%)",
    fill = "Phylum"
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    axis.text.x = element_text(
      size  = 13,
      face  = "italic",
      color = "black"
    ),
    axis.title.y = element_text(
      face  = "bold",
      size  = 14
    ),
    axis.text.y = element_text(
      size  = 12,
      color = "black"
    ),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    legend.title = element_text(face = "bold", size = 13),
    legend.text  = element_text(size = 11),
    legend.key.size = unit(4, "mm"),
    plot.margin = margin(10, 10, 10, 10)
  )

print(p)
