# ============================================================
# 4.2.7 Differential Abundance
# ANCOM-BC2 LFC plots
# ============================================================

library(ggplot2)
library(dplyr)

species_cols <- c(
    "Higher in Ae. aegypti"    = "#2CA02C",
    "Higher in Ae. metallicus" = "#377EB8"
   )
# ------------------------------------------------------------
# 1. Ae. metallicus vs Ae. aegypti
# ------------------------------------------------------------
plot_metallicus <- da_genus$res %>%
     filter(
         q_SpeciesAe_metallicus < 0.05,
        diff_robust_SpeciesAe_metallicus == TRUE
       ) %>%
     mutate(
    Direction = ifelse(
    lfc_SpeciesAe_metallicus > 0,
      "Higher in Ae. metallicus",
      "Higher in Ae. aegypti"
      ),
    taxon = gsub("^g__", "", taxon)
    ) %>%
  arrange(lfc_SpeciesAe_metallicus) %>%
  mutate(
    taxon = factor(taxon, levels = taxon)
     )
  p_metallicus <- ggplot(
    plot_metallicus,
    aes(
      x = lfc_SpeciesAe_metallicus,
      y = taxon,
      fill = Direction
    )
  ) +
  geom_col(width = 0.7) +
  geom_vline(
    xintercept = 0,
     linetype = "dashed"
    ) +
  scale_fill_manual(
  values = species_cols
   ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Log fold change (natural log)",
     y = NULL,
    fill = NULL
   ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
      axis.text.y = element_text(
       size = 10,
      face = "italic"
   ),
    legend.position = "bottom"
) 
print(p_metallicus)


species_cols <- c(
  "Higher in Ae. aegypti"  = "#2CA02C",
  "Higher in Ae. simpsoni" = "#E41A1C"
)
# ------------------------------------------------------------
# 2. Ae. simpsoni vs Ae. aegypti
# ------------------------------------------------------------

plot_simpsoni <- da_genus$res %>%
  filter(
    q_SpeciesAe_simpsoni < 0.05,
    diff_robust_SpeciesAe_simpsoni == TRUE
  ) %>%
  mutate(
    Direction = ifelse(
      lfc_SpeciesAe_simpsoni > 0,
      "Higher in Ae. simpsoni",
      "Higher in Ae. aegypti"
    ),
    taxon = gsub("^g__", "", taxon)
  ) %>%
  arrange(lfc_SpeciesAe_simpsoni) %>%
  mutate(
    taxon = factor(taxon, levels = taxon)
  )

p_simpsoni <- ggplot(
  plot_simpsoni,
  aes(
    x = lfc_SpeciesAe_simpsoni,
    y = taxon,
    fill = Direction
  )
) +
  geom_col(width = 0.7) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  scale_fill_manual(
    values = species_cols
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Log fold change (natural log)",
    y = NULL,
    fill = NULL
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    axis.text.y = element_text(
      size = 10,
      face = "italic"
    ),
    legend.position = "bottom"
  )

print(p_simpsoni)


species_cols <- c(
  "Higher in Ae. metallicus" = "#377EB8",
  "Higher in Ae. simpsoni" = "#E41A1C"
)
# ------------------------------------------------------------
# 3. Ae. metallicus vs Ae. simpsoni (Top 30 Trends Only)
# ------------------------------------------------------------

plot_natives <- da_metal_simpsoni_results %>%
  mutate(
    Direction = ifelse(
      lfc_SpeciesAe_metallicus > 0,
      "Higher in Ae. metallicus",
      "Higher in Ae. simpsoni"
    ),
    # 1. Strip high-level taxonomy prefixes
    taxon = gsub(".+__", "", taxon) 
  ) %>%
  # 2. OPTION 2: Keep only the top 30 largest changes by absolute magnitude
  slice_max(order_by = abs(lfc_SpeciesAe_metallicus), n = 30) %>% 
  arrange(lfc_SpeciesAe_metallicus) %>%
  mutate(
    taxon = factor(taxon, levels = taxon)
  )

p_natives <- ggplot(
  plot_natives,
  aes(
    x = lfc_SpeciesAe_metallicus,
    y = taxon,
    fill = Direction
  )
) +
  geom_col(width = 0.7) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "black",
    linewidth = 0.5
  ) +
  scale_fill_manual(
    values = species_cols
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Log fold change (natural log)",
    y = NULL,
    fill = NULL
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    # 3. Smaller font size and italic face for proper biological names
    axis.text.y = element_text(size = 8.5, face = "italic"), 
    legend.position = "bottom"
  )

# Print the clean plot to your viewer window
print(p_natives)



# ============================================================
# Combined ANCOM-BC2 LFC heatmap
# Native species vs Ae. aegypti
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggtext)
# ------------------------------------------------------------
# 1. Extract significant taxa from BOTH comparisons
# ------------------------------------------------------------

heatmap_data <- da_genus$res %>%
  filter(
    q_SpeciesAe_metallicus < 0.05 |
      q_SpeciesAe_simpsoni < 0.05
  ) %>%
  select(
    taxon,
    lfc_SpeciesAe_metallicus,
    q_SpeciesAe_metallicus,
    diff_robust_SpeciesAe_metallicus,
    lfc_SpeciesAe_simpsoni,
    q_SpeciesAe_simpsoni,
    diff_robust_SpeciesAe_simpsoni
  ) %>%
  mutate(
    taxon = gsub("^g__", "", taxon),
    
    # Keep only significant results in each comparison
    LFC_metallicus = ifelse(
      q_SpeciesAe_metallicus < 0.05 &
        diff_robust_SpeciesAe_metallicus == TRUE,
      lfc_SpeciesAe_metallicus,
      NA
    ),
    
    LFC_simpsoni = ifelse(
      q_SpeciesAe_simpsoni < 0.05 &
        diff_robust_SpeciesAe_simpsoni == TRUE,
      lfc_SpeciesAe_simpsoni,
      NA
    )
  ) %>%
  select(
    taxon,
    LFC_metallicus,
    LFC_simpsoni
  ) %>%
  pivot_longer(
    cols = c(LFC_metallicus, LFC_simpsoni),
    names_to = "Comparison",
    values_to = "LFC"
  ) %>%
  mutate(
    Comparison = recode(
      Comparison,
      LFC_metallicus = "Ae. metallicus vs Ae. aegypti",
      LFC_simpsoni   = "Ae. simpsoni vs Ae. aegypti"
    )
  )

# ------------------------------------------------------------
# 2. Order taxa by their overall differential-abundance signal
# ------------------------------------------------------------

taxon_order <- heatmap_data %>%
  group_by(taxon) %>%
  summarise(
    mean_LFC = mean(LFC, na.rm = TRUE)
  ) %>%
  arrange(mean_LFC) %>%
  pull(taxon)

heatmap_data$taxon <- factor(
  heatmap_data$taxon,
  levels = taxon_order
)

# ------------------------------------------------------------
# 3. Create heatmap
# ------------------------------------------------------------
p_heatmap <- ggplot(
  heatmap_data,
  aes(
    x = Comparison,
    y = taxon,
    fill = LFC
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = ifelse(
        is.na(LFC),
        "",
        sprintf("%.2f", LFC)
      )
    ),
    size = 3.5
  ) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    na.value = "grey95",
    name = "Log fold change"
  ) +
  
  # ---- Italicize species names on x-axis ----
scale_x_discrete(
  labels = c(
    "Ae. metallicus vs Ae. aegypti" =
      expression(
        italic("Ae. metallicus") ~ "vs" ~ italic("Ae. aegypti")
      ),
    "Ae. simpsoni vs Ae. aegypti" =
      expression(
        italic("Ae. simpsoni") ~ "vs" ~ italic("Ae. aegypti")
      )
  )
) +
  
  labs(
    title = NULL,
    subtitle = NULL,
    x = NULL,
    y = NULL
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    axis.text.x = element_text(
      size = 10,
      angle = 20,
      hjust = 1
    ),
    axis.text.y = element_text(
      size = 10,
      face = "italic"
    ),
    panel.grid = element_blank()
  )

print(p_heatmap)

# ============================================================
# Wolbachia relative abundance across Aedes species
# Using the thesis species colour scheme
# ============================================================

library(phyloseq)
library(ggplot2)
library(dplyr)
library(scales)

# ------------------------------------------------------------
# 1. Species colour scheme
# ------------------------------------------------------------

species_cols <- c(
  "Ae. aegypti" = "#2CA02C",
  "Ae. metallicus"     = "#377EB8",
  "Ae. simpsoni"       = "#E41A1C"
)

# ------------------------------------------------------------
# 2. Convert full genus-level dataset to relative abundance
# ------------------------------------------------------------

physeq_genus_rel <- transform_sample_counts(
  physeq_genus,
  function(x) {
    if (sum(x) == 0) {
      return(x)
    } else {
      return(x / sum(x))
    }
  }
)

# ------------------------------------------------------------
# 3. Extract Wolbachia
# ------------------------------------------------------------

wolbachia_ps <- subset_taxa(
  physeq_genus_rel,
  Genus == "g__Wolbachia"
)

# ------------------------------------------------------------
# 4. Convert to data frame
# ------------------------------------------------------------

wolbachia_df <- psmelt(wolbachia_ps)

# ------------------------------------------------------------
# 5. Apply your preferred species labels
# ------------------------------------------------------------

wolbachia_df$Species <- factor(
  wolbachia_df$sample_Species,
  levels = c(
    "Ae_aegypti",
    "Ae_metallicus",
    "Ae_simpsoni"
  ),
  labels = c(
    "Ae. aegypti",
    "Ae. metallicus",
    "Ae. simpsoni"
  )
)

# ------------------------------------------------------------
# 6. Create Wolbachia distribution plot
# ------------------------------------------------------------
# ============================================================
# Wolbachia relative abundance across Aedes species
# ============================================================

p_wolbachia <- ggplot(
  wolbachia_df,
  aes(
    x = Species,
    y = Abundance,
    fill = Species
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.65,
    color = "black",
    na.rm = TRUE
  ) +
  geom_jitter(
    aes(color = Species),
    width = 0.10,
    size = 2,
    alpha = 0.70,
    na.rm = TRUE
  ) +
  scale_fill_manual(
    values = species_cols
  ) +
  scale_color_manual(
    values = species_cols
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 0.1)
  ) +
  scale_x_discrete(
    labels = c(
      "Ae. aegypti" = expression(italic("Ae. aegypti")),
      "Ae. metallicus" = expression(italic("Ae. metallicus")),
      "Ae. simpsoni" = expression(italic("Ae. simpsoni"))
    )
  ) +
  labs(
    title = NULL,
    x = NULL,
    y = expression(
      bolditalic("Wolbachia") ~ bold("Relative abundance")
    )
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14,
      hjust = 0.5
    ),
    axis.text.x = element_text(
      size = 11
    ),
    axis.text.y = element_text(
      size = 10
    ),
    legend.position = "none"
  )

print(p_wolbachia)


