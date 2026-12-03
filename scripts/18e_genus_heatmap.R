# ============================================================
# STEP 1
# Prepare data for heatmap
# ============================================================

rm(list = ls())

library(phyloseq)
library(tidyverse)
library(ggtext)

# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

ps <- readRDS(
  file.path(
    object_dir,
    "phyloseq.rds"
  )
)

# ------------------------------------------------------------
# Relative abundance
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

df <- psmelt(ps.genus)

df <- df %>%
  rename(
    Mosquito = sample_Species
  )

# ------------------------------------------------------------
# Clean genus names
# ------------------------------------------------------------

df$Genus <- gsub(
  "^[a-z]__",
  "",
  df$Genus
)

df$Genus[is.na(df$Genus)] <- "Unclassified"
df$Genus[df$Genus == ""] <- "Unclassified"

# ------------------------------------------------------------
# Keep top 20 genera
# ------------------------------------------------------------

top20 <- df %>%
  group_by(Genus) %>%
  summarise(
    Overall = mean(Abundance),
    .groups = "drop"
  ) %>%
  arrange(desc(Overall)) %>%
  slice(1:20) %>%
  pull(Genus)

df <- df %>%
  filter(
    Genus %in% top20
  )

# ------------------------------------------------------------
# Sum abundance
# ------------------------------------------------------------

df <- df %>%
  group_by(
    Sample,
    Mosquito,
    Genus
  ) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop"
  )

# ------------------------------------------------------------
# Log transform
# ------------------------------------------------------------

df$LogAbundance <- log10(
  df$Abundance + 1e-4
)

# ------------------------------------------------------------
# Species order
# ------------------------------------------------------------

df$Mosquito <- factor(
  df$Mosquito,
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
# Genus order
# ------------------------------------------------------------

genus_order <- df %>%
  group_by(Genus) %>%
  summarise(
    Total = sum(Abundance),
    .groups = "drop"
  ) %>%
  arrange(desc(Total)) %>%
  pull(Genus)

df$Genus <- factor(
  df$Genus,
  levels = rev(genus_order)
)

# ------------------------------------------------------------
# Italicize genus names
# ------------------------------------------------------------

levels(df$Genus) <- paste0(
  "<i>",
  levels(df$Genus),
  "</i>"
)

cat("Data prepared successfully.\n")


# ============================================================
# STEP 2
# Heatmap
# ============================================================

p <- ggplot(
  df,
  aes(
    x = Sample,
    y = Genus,
    fill = LogAbundance
  )
) +
  
  geom_tile(color = "white", linewidth = 0.15) +
  
  facet_grid(
    ~Mosquito,
    scales = "free_x",
    space = "free_x",
    switch = "x"
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "#2166AC",
    limits = c(-4, 0),
    breaks = c(-4, -3, -2, -1, 0),
    labels = c("-4", "-3", "-2", "-1", "0"),
    # Fixed here: wrapped text in bold()
    name = expression(bold(log[10]*"(Relative abundance)"))
  ) +
  
  labs(
    x = "",
    y = "Genus"
  ) +
  
  coord_cartesian(expand = FALSE) +
  
  theme_classic(base_size = 14) +
  
  theme(
    
    # remove sample names
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    # genus labels
    axis.text.y = ggtext::element_markdown(
      size = 12
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 18
    ),
    
    # species labels
    strip.placement = "outside",
    
    strip.background = element_blank(),
    
    strip.text.x.bottom = element_text(
      face = "italic",
      size = 13
    ),
    
    strip.text.x = element_blank(),
    
    panel.spacing.x = unit(1.2, "lines"),
    
    # legend
    legend.title = element_text(
      face = "bold",
      size = 13
    ),
    
    legend.text = element_text(
      size = 12
    ),
    
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    )
    
  ) +
  
  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      ticks = TRUE,
      barheight = unit(5, "cm"),
      barwidth = unit(0.8, "cm"),
      frame.colour = "black"
    )
  )

print(p)
