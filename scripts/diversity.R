
## ===== Batch 1: Installing packages and read metadata file =====

install.packages(c("tidyverse", "vegan", "ape", "readr"))
library(tidyverse)
library(vegan)
library(ape)   # for pcoa()
library(readr)
library(dplyr)
library(ggplot2)
library(tibble)


## Read metadata
# Make sure your sample ID column name is exactly "SampleID"
# If yours is different, rename it:
# meta <- meta %>% rename(SampleID = `sample-id-column-name`)
meta <- read_tsv("//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/metadata.tsv")

meta <- read.delim("//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/metadata.tsv",
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE)

str(meta)
meta

## ===== Batch 2: Alpha diversity (Observed) =====

alpha_observed <- readr::read_tsv(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/alpha_observed.tsv",
  comment = "#",
  show_col_types = FALSE
)

# Inspect
alpha_observed

#Rename columns safely
colnames(alpha_observed)[1:2] <- c("sampleID", "Observed")
colnames(alpha_observed)

#Merge with metadata
alpha_obs_df <- dplyr::left_join(meta, alpha_observed, by = "sampleID")
alpha_obs_df

#Plot Observed richness
ggplot(alpha_obs_df, aes(x = Group, y = Observed)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "Observed ASV richness",
    x = "Group",
    y = "Observed features"
  )

## ===== Batch 3: Alpha diversity (Shannon) =====

alpha_path <- "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/alpha_shannon.tsv"

alpha_shannon <- read_tsv(alpha_path, comment = "#", show_col_types = FALSE)

## QIIME2 alpha TSVs usually have 2 columns: sample ID + value
## Rename them safely regardless of the original names:
colnames(alpha_shannon)[1:2] <- c("sampleID", "Shannon")

## Merge with metadata
alpha_df <- meta %>%
  left_join(alpha_shannon, by = "sampleID")

## Check merge worked
print(alpha_df)

## Plot
ggplot(alpha_df, aes(x = Group, y = Shannon)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 3) +
  theme_minimal() +
  labs(title = "Shannon alpha diversity", x = "Group", y = "Shannon")

## ===== Batch 4: Pielou's Evenness (reads) Alpha diversity =====

# Read evenness TSV
alpha_evenness <- readr::read_tsv(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/alpha_evenness.tsv",
  comment = "#",
  show_col_types = FALSE
)

# Rename columns (sampleID + value)
colnames(alpha_evenness)[1:2] <- c("sampleID", "Evenness")

# Merge with metadata
alpha_even_df <- dplyr::left_join(meta, alpha_evenness, by = "sampleID")

# Check merge
print(alpha_even_df)

# Plot
ggplot(alpha_even_df, aes(x = Group, y = Evenness)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "Evenness (Pielou) alpha diversity",
    x = "Group",
    y = "Evenness"
  )

## ===== Batch 5: Faith PD Alpha diversity =====

# Read Faith PD TSV
alpha_faithpd <- readr::read_tsv(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/alpha_faithpd.tsv",
  comment = "#",
  show_col_types = FALSE
)

# Rename columns
colnames(alpha_faithpd)[1:2] <- c("sampleID", "FaithPD")

# Merge with metadata
alpha_faith_df <- dplyr::left_join(meta, alpha_faithpd, by = "sampleID")

# Check
print(alpha_faith_df)

# Plot
ggplot(alpha_faith_df, aes(x = Group, y = FaithPD)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "Faith's Phylogenetic Diversity",
    x = "Group",
    y = "Faith PD"
  )

## ===== Batch 6: Beta diversity (Bray–Curtis) =====

# Read Bray–Curtis distance matrix
bray <- read_tsv(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/bray_curtis_distance_matrix.tsv",
  show_col_types = FALSE
)

# Inspect
bray

# Convert to matrix
bray_mat <- bray %>%
  column_to_rownames(var = colnames(bray)[1]) %>%
  as.matrix()

# Ensure numeric
bray_mat <- apply(bray_mat, 2, as.numeric)
rownames(bray_mat) <- colnames(bray_mat)

# Convert to distance object
bray_dist <- as.dist(bray_mat)

# Perform PCoA
pcoa_res <- ape::pcoa(bray_dist)

# Prepare data frame for plotting (for more groups)
pcoa_df <- data.frame(
  sampleID = rownames(pcoa_res$vectors),
  PC1 = pcoa_res$vectors[, 1],
  PC2 = pcoa_res$vectors[, 2]
) %>%
  left_join(meta, by = "sampleID")

# Check
print(pcoa_df)

# How many PCoA axes do we have? (FOR THE TWO SAMPLES)
dim(pcoa_res$vectors)

# Make a safe dataframe (PC1 always exists)
pcoa_df <- data.frame(
  sampleID = rownames(pcoa_res$vectors),
  PC1 = pcoa_res$vectors[, 1]
) %>%
  left_join(meta, by = "sampleID")

pcoa_df

#Plot for the two samples
ggplot(pcoa_df, aes(x = sampleID, y = PC1, color = Group)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(title = "PCoA – Bray–Curtis (PC1 only)", x = "Sample", y = "PC1")


# Plot PCoA (for more groups)
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "PCoA – Bray–Curtis beta diversity",
    x = "PC1",
    y = "PC2"
  )

## ===== Batch 7: Beta diversity (Jaccard) =====

# Read Jaccard distance matrix
jaccard <- read_tsv(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/jaccard_distance.tsv",
  show_col_types = FALSE
)

# Inspect
jaccard

# Convert to matrix (base R – same logic as before)
jaccard_mat <- as.matrix(jaccard[, -1])
rownames(jaccard_mat) <- jaccard[[1]]
jaccard_mat

# Convert to distance object
jaccard_dist <- as.dist(jaccard_mat)

jaccard_pcoa <- ape::pcoa(jaccard_dist)
jaccard_pcoa


#Prepare data for plotting (PC1 only)
jaccard_df <- data.frame(
  sampleID = rownames(jaccard_pcoa$vectors),
  PC1 = jaccard_pcoa$vectors[, 1]
) %>%
  left_join(meta, by = "sampleID")

print(jaccard_df)

#Plot Jaccard PCoA (PC1 only)
ggplot(jaccard_df, aes(x = sampleID, y = PC1, color = Group)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "PCoA – Jaccard beta diversity (PC1 only)",
    x = "Sample",
    y = "PC1"
  )

#Generic PCoA plotting code (PC1 vs PC2)

pcoa_df <- data.frame(
  sampleID = rownames(pcoa_res$vectors),
  PC1 = pcoa_res$vectors[, 1],
  PC2 = pcoa_res$vectors[, 2]
) %>%
  dplyr::left_join(meta, by = "sampleID")

ggplot(pcoa_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(
    title = "PCoA (PC1 vs PC2)",
    x = "PC1",
    y = "PC2"
  )

## ===== Batch 8: Beta diversity (Unweighted Unifrac) =====

# Read unweighted UniFrac distance matrix
unw <- read_tsv(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/unweighted_unifrac_distance.tsv",
  show_col_types = FALSE
)

# Inspect
unw

# Convert to matrix (base R)
unw_mat <- as.matrix(unw[, -1])
rownames(unw_mat) <- unw[[1]]
unw_mat

# Convert to distance object
unw_dist <- as.dist(unw_mat)

# PCoA
unw_pcoa <- ape::pcoa(unw_dist)

# Check how many axes exist
dim(unw_pcoa$vectors)

#PLOT A: PC1 ONLY
pcoa_pc1_df <- data.frame(
  sampleID = rownames(pcoa_res$vectors),
  PC1 = pcoa_res$vectors[, 1]
) %>%
  dplyr::left_join(meta, by = "sampleID")

ggplot(pcoa_pc1_df, aes(x = sampleID, y = PC1, color = Group)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "PCoA – PC1",
    x = "Sample",
    y = "PC1"
  )

#PLOT B: PC1 vs PC2
pcoa_pc12_df <- data.frame(
  sampleID = rownames(pcoa_res$vectors),
  PC1 = pcoa_res$vectors[, 1],
  PC2 = pcoa_res$vectors[, 2]
) %>%
  dplyr::left_join(meta, by = "sampleID")

ggplot(pcoa_pc12_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(
    title = "PCoA – PC1 vs PC2",
    x = "PC1",
    y = "PC2"
  )

## ===== Batch 9: Beta diversity (Weighted Unifrac) =====

# Read weighted UniFrac distance matrix
wunifrac <- read_tsv(
  "//wsl.localhost/Ubuntu-24.04/home/sandrachieng/qiime2-microbiome-analysis/results/diversity/07_R_exports/weighted_unifrac_distance.tsv",
  show_col_types = FALSE
)

# Inspect
wunifrac

# Convert to matrix (base R)
wunifrac_mat <- as.matrix(wunifrac[, -1])
rownames(wunifrac_mat) <- wunifrac[[1]]
wunifrac_mat

# Convert to distance object
wunifrac_dist <- as.dist(wunifrac_mat)

# PCoA
wunifrac_pcoa <- ape::pcoa(wunifrac_dist)

# Check axes available (with 2 samples you will see 2 1)
dim(wunifrac_pcoa$vectors)

# Prepare data for plotting (PC1 only)
wunifrac_df <- data.frame(
  sampleID = rownames(wunifrac_pcoa$vectors),
  PC1 = wunifrac_pcoa$vectors[, 1]
) %>%
  left_join(meta, by = "sampleID")

print(wunifrac_df)

# Plot PC1 only (pilot samples)
ggplot(wunifrac_df, aes(x = sampleID, y = PC1, color = Group)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "PCoA – Weighted UniFrac (PC1 only)",
    x = "Sample",
    y = "PC1"
  )

#PC1 vs PC2 plot (Weighted UniFrac)

wunifrac_pc12_df <- data.frame(
  sampleID = rownames(wunifrac_pcoa$vectors),
  PC1 = wunifrac_pcoa$vectors[, 1],
  PC2 = wunifrac_pcoa$vectors[, 2]
) %>%
  dplyr::left_join(meta, by = "sampleID")

ggplot(wunifrac_pc12_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(
    title = "PCoA – Weighted UniFrac (PC1 vs PC2)",
    x = "PC1",
    y = "PC2"
  )
