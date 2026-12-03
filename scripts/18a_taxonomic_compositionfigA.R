# ============================================================
# FIGURE 1B
# INDIVIDUAL MOSQUITO GENUS COMPOSITION
#
# TOP 20 GENERA + OTHER
# ============================================================
# 1. CLEAR ENVIRONMENT
# ============================================================

rm(list = ls())


# ============================================================
# 2. LOAD PACKAGES
# ============================================================

library(phyloseq)
library(tidyverse)
library(RColorBrewer)
library(ggtext)
library(scales)


# ============================================================
# 3. DIRECTORIES
# ============================================================

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

figure_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/figures"

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 4. LOAD PHYLOSEQ OBJECT
# ============================================================

ps <- readRDS(
  file.path(
    object_dir,
    "phyloseq.rds"
  )
)


# ============================================================
# 5. RELATIVE ABUNDANCE
# ============================================================

ps.rel <- transform_sample_counts(
  ps,
  function(x) {
    x / sum(x)
  }
)


# ============================================================
# 6. AGGREGATE TO GENUS LEVEL
# ============================================================

ps.genus <- tax_glom(
  ps.rel,
  taxrank = "Genus"
)


# ============================================================
# 7. CONVERT TO DATA FRAME
# ============================================================

df <- psmelt(ps.genus)


# ============================================================
# 8. IDENTIFY MOSQUITO SPECIES
# ============================================================

df <- df %>%
  rename(
    Mosquito = sample_Species
  )


# ============================================================
# 9. CLEAN GENUS NAMES
# ============================================================

df$Genus <- gsub(
  "^[a-z]__",
  "",
  df$Genus
)

df$Genus[
  is.na(df$Genus) |
    df$Genus == ""
] <- "Unclassified"


# ============================================================
# 10. CALCULATE MEAN ABUNDANCE OF EACH GENUS
#
# This determines the overall Top 20.
# ============================================================

genus_summary <- df %>%
  group_by(Genus) %>%
  summarise(
    MeanRelativeAbundance = mean(
      Abundance,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(
    desc(MeanRelativeAbundance)
  )


# ============================================================
# 11. PRINT ALL GENERA AVAILABLE
# ============================================================

cat("\n")
cat("============================================================\n")
cat("ALL GENERA IN DATASET\n")
cat("============================================================\n")

genus_summary %>%
  mutate(
    Percent = round(
      MeanRelativeAbundance * 100,
      3
    )
  ) %>%
  print(
    n = Inf
  )

cat("============================================================\n\n")


# ============================================================
# 12. SELECT TOP 20 GENERA
# ============================================================

top20 <- genus_summary %>%
  slice_head(
    n = 20
  ) %>%
  pull(
    Genus
  )


# ============================================================
# 13. FORCE WOLBACHIA INTO THE TOP 20
#
# If Wolbachia is not naturally among the first 20,
# replace the 20th genus.
# ============================================================

if (
  "Wolbachia" %in% genus_summary$Genus &&
  !"Wolbachia" %in% top20
) {
  
  top20 <- top20[-length(top20)]
  
  top20 <- c(
    top20,
    "Wolbachia"
  )
  
}


# ============================================================
# 14. RE-ORDER THE FINAL 20 BY ACTUAL ABUNDANCE
#
# Most abundant first.
# ============================================================

final_genus_order <- genus_summary %>%
  filter(
    Genus %in% top20
  ) %>%
  arrange(
    desc(MeanRelativeAbundance)
  ) %>%
  pull(
    Genus
  )


# ============================================================
# 15. CHECK NUMBER OF GENERA
# ============================================================

cat("\n")
cat("============================================================\n")
cat("FINAL TOP 20 GENERA USED IN FIGURE\n")
cat("============================================================\n")

for (
  i in seq_along(final_genus_order)
) {
  
  cat(
    i,
    ". ",
    final_genus_order[i],
    "\n",
    sep = ""
  )
  
}

cat(
  "\nNumber of named genera = ",
  length(final_genus_order),
  "\n",
  sep = ""
)

cat("Plus Other\n")

cat("============================================================\n\n")


# ============================================================
# 16. COLLAPSE EVERYTHING OUTSIDE TOP 20 INTO OTHER
# ============================================================

df <- df %>%
  mutate(
    Genus = ifelse(
      Genus %in% final_genus_order,
      Genus,
      "Other"
    )
  )


# ============================================================
# 17. RE-NORMALIZE WITHIN EACH INDIVIDUAL MOSQUITO
# ============================================================

df <- df %>%
  group_by(
    Sample
  ) %>%
  mutate(
    Abundance = Abundance /
      sum(
        Abundance,
        na.rm = TRUE
      )
  ) %>%
  ungroup()


# ============================================================
# 18. SPECIES ORDER
# ============================================================

species_order <- c(
  "Ae_simpsoni",
  "Ae_metallicus",
  "Ae_aegypti"
)

df$Mosquito <- factor(
  df$Mosquito,
  levels = species_order
)


# ============================================================
# 19. SAMPLE ORDER
# ============================================================

sample_order <- df %>%
  arrange(
    Mosquito,
    Sample
  ) %>%
  distinct(
    Sample
  ) %>%
  pull(
    Sample
  )

df$Sample <- factor(
  df$Sample,
  levels = sample_order
)


# ============================================================
# 20. GENUS FACTOR FOR STACKING
#
# IMPORTANT:
#
# final_genus_order is:
#
# Most abundant
#       ↓
# Least abundant
#
# We put Other separately.
# position_stack(reverse = TRUE) is then used below.
# ============================================================

df$Genus <- factor(
  df$Genus,
  levels = c(
    "Other",
    rev(final_genus_order)
  )
)


# ============================================================
# 21. LOAD YOUR EXISTING COLOURS
# ============================================================

source(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_input/colours.R"
)


# ============================================================
# 22. CREATE COLOURS FOR ALL 20 GENERA + OTHER
#
# Your current colours.R appears to have fewer colours than
# the 20 genera required.
#
# We therefore generate a sufficiently large palette.
# ============================================================

n_genera <- length(final_genus_order)


# Generate 20 visually distinct colours
generated_cols <- colorRampPalette(
  brewer.pal(
    12,
    "Paired"
  )
)(n_genera)


names(generated_cols) <- final_genus_order


# ============================================================
# 23. USE EXISTING COLOURS WHERE AVAILABLE
#
# If a genus already has a colour in genus_cols,
# retain that colour.
#
# Otherwise use the generated colour.
# ============================================================

for (
  genus in final_genus_order
) {
  
  if (
    genus %in% names(genus_cols)
  ) {
    
    generated_cols[genus] <- genus_cols[genus]
    
  }
  
}


# ============================================================
# 24. ADD OTHER COLOUR
# ============================================================

if (
  "Other" %in% names(genus_cols)
) {
  
  generated_cols["Other"] <- genus_cols["Other"]
  
} else {
  
  generated_cols["Other"] <- "grey70"
  
}


# ============================================================
# 25. FINAL COLOUR VECTOR
# ============================================================

cols_plot <- generated_cols[
  c(
    final_genus_order,
    "Other"
  )
]


# ============================================================
# 26. CREATE LEGEND LABELS
#
# EXACTLY:
#
# Most abundant
#       ↓
# Least abundant
#       ↓
# Other
# ============================================================

legend_labels <- c(
  setNames(
    paste0(
      "<i>",
      final_genus_order,
      "</i>"
    ),
    final_genus_order
  ),
  "Other" = "Other"
)


# ============================================================
# 27. CREATE THE PLOT
# ============================================================

p <- ggplot(
  df,
  aes(
    x = Sample,
    y = Abundance,
    fill = Genus
  )
) +
  
  # ----------------------------------------------------------
# STACKED BARS
# ----------------------------------------------------------

geom_col(
  width = 0.95,
  position = position_stack(
    reverse = TRUE
  )
) +
  
  # ----------------------------------------------------------
# FACET BY SPECIES
#
# switch = "x" moves species names to bottom.
# ----------------------------------------------------------

facet_grid(
  ~ Mosquito,
  scales = "free_x",
  space = "free_x",
  switch = "x"
) +
  
  # ----------------------------------------------------------
# COLOURS
# ----------------------------------------------------------

scale_fill_manual(
  values = cols_plot,
  
  # EXACTLY the 20 genera + Other
  breaks = c(
    final_genus_order,
    "Other"
  ),
  
  labels = legend_labels,
  
  drop = FALSE
) +
  
  # ----------------------------------------------------------
# Y AXIS
# ----------------------------------------------------------

scale_y_continuous(
  labels = percent,
  
  breaks = seq(
    0,
    1,
    by = 0.2
  ),
  
  limits = c(
    0,
    1
  ),
  
  expand = c(
    0,
    0
  )
) +
  
  # ----------------------------------------------------------
# LABELS
# ----------------------------------------------------------

labs(
  x = NULL,
  y = "Relative abundance (%)",
  fill = "Genus"
) +
  
  # ----------------------------------------------------------
# THEME
# ----------------------------------------------------------

theme_classic(
  base_size = 14
) +
  
  theme(
    
    # --------------------------------------------------------
    # X AXIS
    # --------------------------------------------------------
    
    axis.text.x = element_blank(),
    
    axis.ticks.x = element_blank(),
    
    # --------------------------------------------------------
    # Y AXIS
    # --------------------------------------------------------
    
    axis.title.y = element_text(
      face = "bold",
      size = 17
    ),
    
    axis.text.y = element_text(
      size = 12
    ),
    
    # --------------------------------------------------------
    # SPECIES LABELS AT BOTTOM
    # --------------------------------------------------------
    
    strip.placement = "outside",
    
    strip.background = element_blank(),
    
    strip.text.x.bottom = element_text(
      face = "italic",
      size = 15,
      margin = margin(
        t = 8
      )
    ),
    
    # --------------------------------------------------------
    # LEGEND ON RIGHT
    # --------------------------------------------------------
    
    legend.position = "right",
    
    legend.title = element_text(
      face = "bold",
      size = 14
    ),
    
    legend.text = ggtext::element_markdown(
      size = 11
    ),
    
    legend.key.height = unit(
      0.55,
      "cm"
    ),
    
    legend.key.width = unit(
      0.6,
      "cm"
    ),
    
    legend.spacing.y = unit(
      0.15,
      "cm"
    ),
    
    # --------------------------------------------------------
    # PANEL SPACING
    # --------------------------------------------------------
    
    panel.spacing.x = unit(
      1.2,
      "lines"
    )
  ) +
  
  # ----------------------------------------------------------
# LEGEND
#
# ONE COLUMN = ALL 20 GENERA + OTHER
# ----------------------------------------------------------

guides(
  fill = guide_legend(
    ncol = 1,
    byrow = TRUE
  )
)


# ============================================================
# 28. DISPLAY
# ============================================================

print(p)
