library(phyloseq)
library(tidyverse)
library(biomformat)
library(Biostrings)

# ---- OTU table ----
# 1) Read biom 
otu_biom <- read_biom("//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/export_phyloseq/feature-table.biom")

# Extract the count matrix from the biom object
otu_mat <- biom_data(otu_biom)

# 2) Extract matrix and build OTU table
otu_mat <- biom_data(otu_biom)
otu_ps <- otu_table(as.matrix(otu_mat), taxa_are_rows = TRUE)

otu_ps

# ---- Taxonomy ----
tax <- read.table(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/export_phyloseq/taxonomy.tsv",
  header = TRUE,
  sep = "\t",
  row.names = 1,
  comment.char = "",
  quote = "",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

colnames(tax)
head(tax)
head(rownames(tax))

# Quick look
dim(tax)
head(tax)


# Split taxonomy strings
tax_list <- strsplit(tax$Taxon, ";")

# Find the max number of ranks present
max_ranks <- max(lengths(tax_list))

# Pad each taxonomy vector to the same length (fill missing ranks with NA)
tax_pad <- lapply(tax_list, function(x) {
  x <- trimws(x)
  length(x) <- max_ranks
  x
})

# Make matrix
tax_mat <- do.call(rbind, tax_pad)

# IMPORTANT: put ASV IDs as row names (this fixes the sp1/sp2 issue)
rownames(tax_mat) <- rownames(tax)

# OPTIONAL: remove prefixes like d__, p__ etc (keep or remove—either is fine)
tax_mat <- apply(tax_mat, 2, function(x) gsub("^[a-z]__","", x))

# Name the columns (up to max_ranks)
rank_names <- c("Kingdom","Phylum","Class","Order","Family","Genus","Species")
colnames(tax_mat) <- rank_names[seq_len(ncol(tax_mat))]

tax_ps <- tax_table(as.matrix(tax_mat))
tax_ps


#Build the phyloseq object (OTU + taxonomy)
ps <- phyloseq(otu_ps, tax_ps)
ps

# ---- Metadata ----
meta <- read.table(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/metadata/sample-metadata.tsv",
  header = TRUE,
  sep = "\t",
  row.names = 1,
  comment.char = "",
  check.names = FALSE
)

meta_ps <- sample_data(meta)

# ---- Build phyloseq object ----
ps <- phyloseq(otu_ps, tax_ps, meta_ps)
ps

# ---- Simpson & Inverse Simpson ----
#This tells us:what the 2 samples are called and what your 1 metadata variable is called (e.g., Group)
colnames(sample_data(ps))
sample_data(ps)

# Compute alpha diversity indices
alpha_div <- estimate_richness(
  ps,
  measures = c("Simpson", "InvSimpson")
)

alpha_div

# ---- Plotting Simpson & Inverse Simpson ----
#Prepare the data for plotting
# Convert sample_data to a regular data.frame
meta_df <- data.frame(sample_data(ps))
meta_df$SampleID <- rownames(meta_df)

# Add SampleID to alpha_div
alpha_div$SampleID <- rownames(alpha_div)

# Merge alpha diversity with metadata
alpha_div <- merge(alpha_div, meta_df, by = "SampleID")

alpha_div

# ----- Plot Simpson (1 − D) ----
library(ggplot2)

ggplot(alpha_div, aes(x = SampleID, y = Simpson, fill = group)) +
  geom_col(width = 0.6) +
  ylim(0, 1) +
  labs(
    title = "Simpson Diversity (1 − D)",
    y = "Simpson diversity",
    x = "Sample"
  ) +
  theme_minimal()

# ----- Plot Inverse Simpson (effective number of dominant taxa) ----
ggplot(alpha_div, aes(x = SampleID, y = InvSimpson, fill = group)) +
  geom_col(width = 0.6) +
  labs(
    title = "Inverse Simpson Diversity",
    y = "Effective number of dominant taxa",
    x = "Sample"
  ) +
  theme_minimal()

# ----- Visualizing dominance (the why behind Simpson) ----
# Convert counts to relative abundance
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))

ps_rel

# Get top taxa by abundance per sample
top_taxa <- psmelt(ps_rel) %>%
  group_by(Sample) %>%
  arrange(desc(Abundance)) %>%
  slice_head(n = 10)

top_taxa

# ----- Visualizing dominance (barplot of top taxa) ----
#Prepare top 10 taxa only
top_taxa_plot <- top_taxa %>%
  mutate(Genus = ifelse(is.na(Genus) | Genus == "", "Unclassified", Genus)) %>%
  group_by(Sample) %>%
  arrange(desc(Abundance))

#Plot: dominance barplot
ggplot(top_taxa_plot,
       aes(x = reorder(Genus, -Abundance),
           y = Abundance,
           fill = Genus)) +
  geom_col(show.legend = FALSE) +
  facet_wrap(~ Sample, scales = "free_x") +
  labs(
    title = "Top 10 taxa driving dominance",
    y = "Relative abundance",
    x = "Genus"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# ----- Create ranked abundance data (no plotting yet) ----
library(dplyr)
library(ggplot2)

# Melt phyloseq to long format (Sample, OTU, Abundance, taxonomy…)
df_rel <- psmelt(ps_rel)

# Keep only taxa with >0 abundance, rank within each sample
rank_df <- df_rel %>%
  filter(Abundance > 0) %>%
  group_by(Sample) %>%
  arrange(desc(Abundance), .by_group = TRUE) %>%
  mutate(Rank = row_number()) %>%
  ungroup()

# Quick check: how many taxa are present per sample?
rank_df %>%
  group_by(Sample) %>%
  summarise(n_taxa_present = n())

# ----- Plot rank–abundance curves (core visualization) ----
ggplot(rank_df,
       aes(x = Rank, y = Abundance, color = Sample)) +
  geom_line(size = 1) +
  geom_point(size = 1.5) +
  scale_y_log10() +
  labs(
    title = "Rank–abundance curves",
    x = "Taxon rank (most → least abundant)",
    y = "Relative abundance (log scale)"
  ) +
  theme_minimal()
