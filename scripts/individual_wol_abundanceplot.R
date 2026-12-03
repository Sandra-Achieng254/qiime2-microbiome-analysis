# ============================================================
# WOLBACHIA RELATIVE ABUNDANCE — INDIVIDUAL MOSQUITOES
# Separate bar plots by species
# ============================================================

library(phyloseq)
library(dplyr)
library(ggplot2)
library(stringr)

# ============================================================
# 1. LOAD PHYLOSEQ OBJECT
# ============================================================

object_dir <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/16s_RNA_Analysis/R_analysis/objects"

ps <- readRDS(
  file.path(object_dir, "phyloseq_rarefied.rds")
)

cat("Samples:", nsamples(ps), "\n")
cat("Taxa:", ntaxa(ps), "\n")


# ============================================================
# 2. EXTRACT TAXONOMY
# ============================================================

tax <- as.data.frame(tax_table(ps))

tax$TaxonID <- rownames(tax)


# ============================================================
# 3. IDENTIFY WOLBACHIA ASVs
# ============================================================

wolbachia_taxa <- tax$TaxonID[
  !is.na(tax$Genus) &
    str_trim(tax$Genus) == "g__Wolbachia"
]

cat(
  "\nNumber of Wolbachia ASVs:",
  length(wolbachia_taxa),
  "\n"
)


# ============================================================
# 4. EXTRACT OTU TABLE
# ============================================================

otu <- as(otu_table(ps), "matrix")

# Convert to samples × taxa
if (taxa_are_rows(ps)) {
  otu <- t(otu)
}


# ============================================================
# 5. CALCULATE WOLBACHIA READS PER INDIVIDUAL
# ============================================================

wolbachia_reads <- rowSums(
  otu[, intersect(wolbachia_taxa, colnames(otu)), drop = FALSE]
)

# Total bacterial reads
total_bacterial_reads <- rowSums(otu)

# Wolbachia relative abundance
wolbachia_percent <- 
  (wolbachia_reads / total_bacterial_reads) * 100


# ============================================================
# 6. CREATE DATA FRAME
# ============================================================

wolbachia_df <- data.frame(
  Sample = names(wolbachia_percent),
  Wolbachia_reads = as.numeric(wolbachia_reads),
  Total_bacterial_reads = as.numeric(total_bacterial_reads),
  Wolbachia_percent = as.numeric(wolbachia_percent)
)


# ============================================================
# 7. ASSIGN SPECIES FROM SAMPLE ID
# ============================================================
# SM = Ae. simpsoni
# MM = Ae. metallicus
# AM = Ae. aegypti

wolbachia_df <- wolbachia_df %>%
  mutate(
    Species = case_when(
      str_detect(Sample, "^SM") ~ "Ae. simpsoni",
      str_detect(Sample, "^MM") ~ "Ae. metallicus",
      str_detect(Sample, "^AM") ~ "Ae. aegypti",
      TRUE ~ NA_character_
    )
  )


# ============================================================
# 8. CHECK SPECIES ASSIGNMENT
# ============================================================

cat("\n=============================================\n")
cat("NUMBER OF INDIVIDUALS PER SPECIES\n")
cat("=============================================\n")

print(
  table(wolbachia_df$Species, useNA = "ifany")
)


# ============================================================
# 9. PRINT EVERY INDIVIDUAL
# ============================================================

cat("\n=============================================\n")
cat("WOLBACHIA ABUNDANCE — EVERY INDIVIDUAL\n")
cat("=============================================\n\n")

wolbachia_df %>%
  arrange(Species, desc(Wolbachia_percent)) %>%
  print(row.names = FALSE)


# ============================================================
# 10. SET SPECIES ORDER
# ============================================================

wolbachia_df$Species <- factor(
  wolbachia_df$Species,
  levels = c(
    "Ae. simpsoni",
    "Ae. metallicus",
    "Ae. aegypti"
  )
)


# ============================================================
# 11. ORDER INDIVIDUALS WITHIN EACH SPECIES
# ============================================================

wolbachia_df <- wolbachia_df %>%
  group_by(Species) %>%
  arrange(desc(Wolbachia_percent), .by_group = TRUE) %>%
  mutate(
    Sample = factor(
      Sample,
      levels = Sample
    )
  ) %>%
  ungroup()


# ============================================================
# 12. WOLBACHIA INDIVIDUAL ABUNDANCE BAR PLOT
# ============================================================

p_wolbachia <- ggplot(
  wolbachia_df,
  aes(
    x = Sample,
    y = Wolbachia_percent,
    fill = Species
  )
) +
  
  geom_col(
    width = 0.8,
    colour = "white",
    linewidth = 0.2
  ) +
  
  facet_wrap(
    ~ Species,
    scales = "free_x",
    nrow = 1
  ) +
  
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  scale_fill_manual(
    values = c(
      "Ae. simpsoni" = "#E41A1C",
      "Ae. metallicus" = "#377EB8",
      "Ae. aegypti" = "#4DAF4A"
    )
  ) +
  
  labs(
    x = "Individual mosquito",
    y = expression(bolditalic("Wolbachia") ~ bold(" Relative abundance (%)"))
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    legend.position = "none",
    
    axis.text.x = element_text(
      angle = 90,
      vjust = 0.5,
      hjust = 1,
      size = 8
    ),
    
    axis.title = element_text(
      face = "bold"
    ),
    
    strip.text = element_text(
      face = "italic",
      size = 14
    ),
    
    strip.background = element_blank(),
    
    panel.spacing = unit(1.2, "lines")
  )


# ============================================================
# 13. DISPLAY THE FIGURE
# ============================================================

print(p_wolbachia)
