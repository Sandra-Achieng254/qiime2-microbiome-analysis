# ============================================================
# FIGURE 1B
# Individual mosquito genus composition
# Top 20 genera + Other
# ============================================================

rm(list = ls())

library(phyloseq)
library(tidyverse)
library(RColorBrewer)
library(ggtext)
library(scales)

# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

figure_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/figures"

dir.create(figure_dir,
           recursive = TRUE,
           showWarnings = FALSE)

# ------------------------------------------------------------
# Load phyloseq object
# ------------------------------------------------------------

ps <- readRDS(file.path(object_dir,
                        "phyloseq.rds"))

# ------------------------------------------------------------
# Remove non-bacterial taxa
# ------------------------------------------------------------

ps <- subset_taxa(
  ps,
  Kingdom == "d__Bacteria"
)

# Remove taxa with missing taxonomy (if any)
ps <- prune_taxa(
  taxa_sums(ps) > 0,
  ps
)

# ------------------------------------------------------------
# Relative abundance
# ------------------------------------------------------------

ps.rel <- transform_sample_counts(
  ps,
  function(x) x/sum(x)
)

# ------------------------------------------------------------
# Collapse to genus
# ------------------------------------------------------------

ps.genus <- tax_glom(
  ps.rel,
  taxrank = "Genus"
)

df <- psmelt(ps.genus)

df <- df %>%
  rename(
    Mosquito = sample_Species
  )

# Clean taxonomy names

df$Genus <- gsub("^[a-z]__", "", df$Genus)

df$Genus[is.na(df$Genus)] <- "Unclassified"
df$Genus[df$Genus==""] <- "Unclassified"

# ------------------------------------------------------------
# Top 20 genera
# ------------------------------------------------------------

# Mean relative abundance across all samples
genus_summary <- df %>%
  group_by(Genus) %>%
  summarise(
    MeanRelativeAbundance = mean(Abundance),
    .groups = "drop"
  ) %>%
  arrange(desc(MeanRelativeAbundance))

# -------------------------
# Print Top 10 to console
# -------------------------

cat("\n")
cat("=============================================\n")
cat("Top 10 genera by mean relative abundance (%)\n")
cat("=============================================\n")

genus_summary %>%
  slice(1:10) %>%
  mutate(
    Percent = round(MeanRelativeAbundance * 100, 2)
  ) %>%
  select(Genus, Percent) %>%
  print(n = 10)

cat("=============================================\n\n")

# -------------------------
# Keep Top 20 for plotting
# -------------------------

top20 <- genus_summary %>%
  slice(1:20) %>%
  pull(Genus)

# Always keep Wolbachia
top20 <- unique(c("Wolbachia", top20))

# Replace remaining genera with Other
df$Genus <- ifelse(
  df$Genus %in% top20,
  df$Genus,
  "Other"
)

# ------------------------------------------------------------
# Normalize
# ------------------------------------------------------------

df <- df %>%
  group_by(Sample) %>%
  mutate(
    Abundance=Abundance/sum(Abundance)
  ) %>%
  ungroup()

# ------------------------------------------------------------
# Mean relative abundance by mosquito species
# ------------------------------------------------------------

species_summary <- df %>%
  group_by(Mosquito, Genus) %>%
  summarise(
    MeanRelativeAbundance = mean(Abundance),
    .groups = "drop"
  ) %>%
  arrange(
    Mosquito,
    desc(MeanRelativeAbundance)
  )

cat("\n")
cat("====================================================\n")
cat("Top 10 genera within each mosquito species (%)\n")
cat("====================================================\n")

species_summary %>%
  group_by(Mosquito) %>%
  slice_max(
    MeanRelativeAbundance,
    n = 10,
    with_ties = FALSE
  ) %>%
  mutate(
    Percent = round(
      MeanRelativeAbundance * 100,
      2
    )
  ) %>%
  select(
    Mosquito,
    Genus,
    Percent
  ) %>%
  print(n = Inf)

cat("====================================================\n")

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
  levels=species_order
)

# ------------------------------------------------------------
# Sample order
# ------------------------------------------------------------

sample_order <- df %>%
  arrange(Mosquito,Sample) %>%
  pull(Sample) %>%
  unique()

df$Sample <- factor(
  df$Sample,
  levels=sample_order
)

# ------------------------------------------------------------
# Genus order
# ------------------------------------------------------------

genus.order <- df %>%
  filter(Genus!="Other") %>%
  group_by(Genus) %>%
  summarise(
    Total=sum(Abundance),
    .groups="drop"
  ) %>%
  arrange(desc(Total)) %>%
  pull(Genus)

genus.order <- c(
  "Wolbachia",
  setdiff(genus.order,"Wolbachia"),
  "Other"
)

df$Genus <- factor(
  df$Genus,
  levels=rev(genus.order)
)

# ------------------------------------------------------------
# Italic legend
# ------------------------------------------------------------

levels(df$Genus) <- ifelse(
  levels(df$Genus)=="Other",
  "Other",
  paste0("<i>",levels(df$Genus),"</i>")
)


# ------------------------------------------------------------
# Load colour palette
# ------------------------------------------------------------

source("//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_input/colours.R")

cols_plot <- genus_cols

names(cols_plot) <- ifelse(
  names(cols_plot) == "Other",
  "Other",
  paste0("<i>", names(cols_plot), "</i>")
)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  df,
  aes(
    x = Sample,
    y = Abundance,
    fill = Genus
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
    expand = c(0, 0),
    limits = c(0, 1)
  ) +
  
  labs(
    x = "",
    y = "Relative abundance (%)",
    fill = "Genus"
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    
    # Remove sample names
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    # Put species names at the bottom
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
    
    legend.text = ggtext::element_markdown(
      size = 12
    ),
    
    panel.spacing.x = unit(1.5, "lines")
    
  )

print(p)

length(top20)
top20

table(df$Genus)
length(genus_cols)
names(genus_cols)

