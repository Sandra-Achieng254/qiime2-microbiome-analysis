# ============================================================
# FIGURE 1B
# Individual mosquito phylum composition
# All bacterial phyla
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
# Collapse to phylum
# ------------------------------------------------------------

ps.phylum <- tax_glom(
  ps.rel,
  taxrank = "Phylum"
)

df <- psmelt(ps.phylum)

df <- df %>%
  rename(
    Mosquito = sample_Species
  )

# ------------------------------------------------------------
# Clean taxonomy names
# ------------------------------------------------------------

df$Phylum <- gsub(
  "^[a-z]__",
  "",
  df$Phylum
)

df$Phylum[is.na(df$Phylum)] <- "Unclassified"
df$Phylum[df$Phylum == ""] <- "Unclassified"

# ------------------------------------------------------------
# Normalise again after agglomeration
# ------------------------------------------------------------

df <- df %>%
  group_by(Sample) %>%
  mutate(
    Abundance = Abundance / sum(Abundance)
  ) %>%
  ungroup()

# ------------------------------------------------------------
# Overall phylum abundance
# ------------------------------------------------------------

phylum_summary <- df %>%
  group_by(Phylum) %>%
  summarise(
    MeanRelativeAbundance = mean(Abundance),
    .groups = "drop"
  ) %>%
  arrange(
    desc(MeanRelativeAbundance)
  )

cat("\n")
cat("=====================================================\n")
cat("Overall mean relative abundance of bacterial phyla (%)\n")
cat("=====================================================\n")

phylum_summary %>%
  mutate(
    Percent = round(
      MeanRelativeAbundance * 100,
      2
    )
  ) %>%
  select(
    Phylum,
    Percent
  ) %>%
  print(n = Inf)

cat("=====================================================\n\n")

# ------------------------------------------------------------
# Mean abundance within each mosquito species
# ------------------------------------------------------------

species_summary <- df %>%
  group_by(
    Mosquito,
    Phylum
  ) %>%
  summarise(
    MeanRelativeAbundance = mean(Abundance),
    .groups = "drop"
  ) %>%
  arrange(
    Mosquito,
    desc(MeanRelativeAbundance)
  )

cat("\n")
cat("=====================================================\n")
cat("Mean relative abundance within each mosquito species (%)\n")
cat("=====================================================\n")

species_summary %>%
  mutate(
    Percent = round(
      MeanRelativeAbundance * 100,
      2
    )
  ) %>%
  print(n = Inf)

cat("=====================================================\n")

# ------------------------------------------------------------
# Species order
# ------------------------------------------------------------

species_order <- c(
  "Ae_simpsoni",
  "Ae_metallicus",
  "Ae_aegypti"
)

df$Mosquito <- factor(
  df$Mosquito,
  levels = species_order
)

# ------------------------------------------------------------
# Sample order
# ------------------------------------------------------------

sample_order <- df %>%
  arrange(
    Mosquito,
    Sample
  ) %>%
  pull(Sample) %>%
  unique()

df$Sample <- factor(
  df$Sample,
  levels = sample_order
)

# ------------------------------------------------------------
# Order phyla by abundance
# ------------------------------------------------------------

phylum.order <- df %>%
  group_by(Phylum) %>%
  summarise(
    Total = sum(Abundance),
    .groups = "drop"
  ) %>%
  arrange(
    desc(Total)
  ) %>%
  pull(Phylum)

df$Phylum <- factor(
  df$Phylum,
  levels = rev(phylum.order)
)

# ------------------------------------------------------------
# Load colour palette
# ------------------------------------------------------------

source(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_input/colours_phylum.R"
)

cols_plot <- phylum_cols

# Check that every phylum has a colour

missing_cols <- setdiff(
  levels(df$Phylum),
  names(cols_plot)
)

if(length(missing_cols) > 0){
  
  stop(
    paste(
      "Missing colours for:",
      paste(missing_cols, collapse = ", ")
    )
  )
  
}

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  df,
  aes(
    x = Sample,
    y = Abundance,
    fill = Phylum
  )
) +
  
  geom_col(
    width = 0.95
  ) +
  
  facet_grid(
    ~Mosquito,
    scales = "free_x",
    space = "free_x",
    switch = "x"
  ) +
  
  scale_fill_manual(
    values = cols_plot
  ) +
  
  scale_y_continuous(
    labels = percent,
    expand = c(0,0),
    limits = c(0,1)
  ) +
  
  labs(
    x = "",
    y = "Relative abundance (%)",
    fill = "Phylum"
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    
    axis.text.x = element_blank(),
    
    axis.ticks.x = element_blank(),
    
    strip.placement = "outside",
    
    strip.background = element_blank(),
    
    strip.text.x.bottom = element_text(
      face = "italic",
      size = 14
    ),
    
    strip.text.x = element_blank(),
    
    axis.title.y = element_text(
      face = "bold",
      size = 18
    ),
    
    axis.text.y = element_text(
      size = 13
    ),
    
    legend.title = element_text(
      face = "bold",
      size = 15
    ),
    
    legend.text = element_text(
      size = 12
    ),
    
    panel.spacing.x = unit(
      1.5,
      "lines"
    )
    
  )

print(p)
