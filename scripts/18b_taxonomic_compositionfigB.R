# ============================================================
# TAXONOMIC COMPOSITION
# Top 10 genera (mean relative abundance)
# ============================================================

rm(list = ls())

cat("=========================================\n")
cat("Taxonomic composition\n")
cat("=========================================\n\n")

# ------------------------------------------------------------
# Libraries
# ------------------------------------------------------------

library(phyloseq)
library(tidyverse)
library(RColorBrewer)
library(scales)
library(ggtext)

# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

figure_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/figures"

table_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/tables"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load phyloseq object
# ------------------------------------------------------------

ps <- readRDS(file.path(object_dir, "phyloseq.rds"))

cat("Samples :", nsamples(ps), "\n")
cat("ASVs    :", ntaxa(ps), "\n\n")

# ------------------------------------------------------------
# Convert to relative abundance
# ------------------------------------------------------------

ps.rel <- transform_sample_counts(
  ps,
  function(x) x / sum(x)
)

# ------------------------------------------------------------
# Collapse to genus
# ------------------------------------------------------------

ps.genus <- tax_glom(
  ps.rel,
  taxrank = "Genus"
)

# ------------------------------------------------------------
# Convert to dataframe
# ------------------------------------------------------------

df <- psmelt(ps.genus)

# Rename mosquito metadata column
df <- df %>%
  rename(
    Mosquito = sample_Species
  )

# Clean taxonomy names
df$Genus <- gsub("^[a-z]__", "", df$Genus)

df$Genus[is.na(df$Genus)] <- "Unclassified"
df$Genus[df$Genus == ""] <- "Unclassified"

# ------------------------------------------------------------
# Mean relative abundance
# ------------------------------------------------------------

plot.df <- df %>%
  group_by(Mosquito, Genus) %>%
  summarise(
    MeanAbundance = mean(Abundance),
    .groups = "drop"
  )

# ------------------------------------------------------------
# Top 10 genera
# ------------------------------------------------------------

top10 <- plot.df %>%
  group_by(Genus) %>%
  summarise(
    Overall = mean(MeanAbundance),
    .groups = "drop"
  ) %>%
  arrange(desc(Overall)) %>%
  slice(1:10) %>%
  pull(Genus)

# Always retain Wolbachia

top10 <- unique(c(top10, "Wolbachia"))

# ------------------------------------------------------------
# Group remaining genera as Other
# ------------------------------------------------------------

plot.df$Genus <- ifelse(
  plot.df$Genus %in% top10,
  plot.df$Genus,
  "Other"
)

plot.df <- plot.df %>%
  group_by(Mosquito, Genus) %>%
  summarise(
    MeanAbundance = sum(MeanAbundance),
    .groups = "drop"
  )

# ------------------------------------------------------------
# Renormalize so each mosquito sums to 100%
# ------------------------------------------------------------

plot.df <- plot.df %>%
  group_by(Mosquito) %>%
  mutate(
    MeanAbundance = MeanAbundance / sum(MeanAbundance)
  ) %>%
  ungroup()

# ------------------------------------------------------------
# Order mosquito species
# ------------------------------------------------------------

plot.df$Mosquito <- factor(
  plot.df$Mosquito,
  levels = c(
    "Ae_simpsoni",
    "Ae_metallicus",
    "Ae_aegypti"
  ),
  labels = c(
    "Ae. simpsoni",
    "Ae. metallicus",
    "Ae. aegypti"
  )
)

# ------------------------------------------------------------
# Order genera by abundance
# ------------------------------------------------------------

genus.order <- plot.df %>%
  filter(Genus != "Other") %>%
  group_by(Genus) %>%
  summarise(
    Total = sum(MeanAbundance),
    .groups = "drop"
  ) %>%
  arrange(desc(Total)) %>%
  pull(Genus)

genus.order <- c(genus.order, "Other")

plot.df$Genus <- factor(
  plot.df$Genus,
  levels = genus.order
)

# ------------------------------------------------------------
# Italicize legend labels
# ------------------------------------------------------------

levels(plot.df$Genus) <-
  ifelse(
    levels(plot.df$Genus) == "Other",
    "Other",
    paste0("<i>", levels(plot.df$Genus), "</i>")
  )

# ------------------------------------------------------------
# Colour palette
# ------------------------------------------------------------

cols <- c(
  "Wolbachia"      = "#00E5FF",  # Electric Cyan
  "Asaia"          = "#002FFF",  # Vivid Blue
  "Tanticharoenia" = "#39FF14",  # Neon Green
  "Rahnella1"      = "#FF007F",  # Neon Pink / Fuchsia
  "Raoultella"     = "#FF0000",  # Pure Bright Red
  "Halomonas"      = "#FF9100",  # Intense Orange
  "Acinetobacter"  = "#BD00FF",  # Electric Purple
  "Pseudomonas"    = "#FFE600",  # Bright Laser Yellow
  "Curvibacter"    = "#00FF66",  # Spring Green
  "Brochothrix"    = "#FF00D6",  # Hot Magenta
  "Other"          = "#6E6E6E"   # Solid Neutral Gray (keeps the focus on the main genera)
)

names(cols) <- levels(plot.df$Genus)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  plot.df,
  aes(
    Mosquito,
    MeanAbundance,
    fill = Genus
  )
) +
  
  geom_col(
    colour = "black",
    linewidth = 0.25,
    width = 0.75
  ) +
  
  scale_fill_manual(values = cols) +
  
  scale_y_continuous(
    labels = percent,
    expand = c(0,0),
    limits = c(0,1)
  ) +
  
  labs(
    x = "",
    y = "Relative abundance (%)",
    fill = "Genus"
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    
    axis.text.x = element_text(
      face = "italic",
      size = 13
    ),
    
    axis.text.y = element_text(size = 12),
    
    axis.title.y = element_text(
      face = "bold",
      size = 16
    ),
    
    legend.title = element_text(
      face = "bold",
      size = 14
    ),
    
    legend.text = ggtext::element_markdown(
      size = 11
    )
    
  )

print(p)

# ------------------------------------------------------------
# Save figure
# ------------------------------------------------------------

ggsave(
  file.path(
    figure_dir,
    "Figure_01_Genus_Composition.png"
  ),
  p,
  width = 8,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(
    figure_dir,
    "Figure_01_Genus_Composition.pdf"
  ),
  p,
  width = 8,
  height = 6
)

# ------------------------------------------------------------
# Export plotting table
# ------------------------------------------------------------

write.csv(
  plot.df,
  file.path(
    table_dir,
    "Figure_01_Genus_Composition.csv"
  ),
  row.names = FALSE
)

cat("\n=========================================\n")
cat("Analysis completed successfully!\n")
cat("=========================================\n")