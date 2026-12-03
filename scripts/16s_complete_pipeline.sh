#!/bin/bash

# ================================================================
# COMPLETE 16S rRNA GENE QIIME2 PIPELINE
#
# Purpose:
#   Complete paired-end 16S rRNA gene analysis from raw FASTQ
#   files through taxonomic assignment and removal of unwanted
#   non-bacterial features.
#
# Workflow:
#
#   1. Create paired-end manifest
#   2. Import FASTQ files into QIIME2
#   3. Summarize raw reads
#   4. Remove V3-V4 primers
#   5. Summarize trimmed reads
#   6. DADA2 denoising
#   7. Summarize DADA2 outputs
#   8. Assign taxonomy using SILVA 138
#   9. Remove:
#        - Eukaryota
#        - mitochondria
#        - chloroplast
#        - unassigned ASVs
#  10. Summarize final bacterial feature table
#
# Author: Sandra Achieng
# Date: 2026
# ================================================================


# ================================================================
# STOP SCRIPT IF ANY COMMAND FAILS
# ================================================================

set -e

# ================================================================
# PROJECT DIRECTORIES
# ================================================================

BASE="/home/sandrachieng/16s_RNA_Analysis"

# Raw FASTQ files
RAW_DIR="$BASE/raw_data/whole body samples"

# Separate project directory for the 8 ovary samples
PROJECT="$BASE/whole body samples"

# Output directories
METADATA_DIR="$PROJECT/metadata"
QIIME_DIR="$PROJECT/qiime2"
LOG_DIR="$PROJECT/logs"

# Manifest
MANIFEST="$METADATA_DIR/manifest.tsv"

# SILVA classifier
CLASSIFIER="$BASE/classifier/silva-138-99-nb-classifier.qza"

# ================================================================
# CREATE OUTPUT DIRECTORIES
# ================================================================

mkdir -p "$METADATA_DIR"
mkdir -p "$QIIME_DIR"
mkdir -p "$LOG_DIR"

# ================================================================
# DADA2 PARAMETERS
# ================================================================

TRUNC_LEN_F=280
TRUNC_LEN_R=270

THREADS=1

N_READS_LEARN=250000


# ================================================================
# CREATE OUTPUT DIRECTORIES
# ================================================================

mkdir -p "$METADATA_DIR"
mkdir -p "$QIIME_DIR"


# ================================================================
# START
# ================================================================

echo
echo "================================================================"
echo "        COMPLETE 16S rRNA GENE QIIME2 ANALYSIS PIPELINE"
echo "================================================================"
echo

echo "Project directory:"
echo "$PROJECT"

echo
echo "Raw data directory:"
echo "$RAW_DIR"

echo
echo "QIIME2 output directory:"
echo "$QIIME_DIR"

echo


# ================================================================
# CHECK RAW DATA DIRECTORY
# ================================================================

echo "================================================================"
echo "STEP 1: Checking raw FASTQ files"
echo "================================================================"
echo

if [ ! -d "$RAW_DIR" ]; then
    echo "ERROR: Raw data directory does not exist:"
    echo "$RAW_DIR"
    exit 1
fi

FORWARD_COUNT=$(find "$RAW_DIR" -maxdepth 1 -type f -name "*_1.fastq.gz" | wc -l)

REVERSE_COUNT=$(find "$RAW_DIR" -maxdepth 1 -type f -name "*_2.fastq.gz" | wc -l)

echo "Forward reads found: $FORWARD_COUNT"
echo "Reverse reads found: $REVERSE_COUNT"
echo

if [ "$FORWARD_COUNT" -eq 0 ]; then
    echo "ERROR: No forward FASTQ files found."
    echo
    echo "Expected filenames similar to:"
    echo "sample01_1.fastq.gz"
    echo "sample02_1.fastq.gz"
    exit 1
fi

if [ "$FORWARD_COUNT" -ne "$REVERSE_COUNT" ]; then
    echo "ERROR: Number of forward and reverse reads does not match."
    echo
    echo "Forward reads: $FORWARD_COUNT"
    echo "Reverse reads: $REVERSE_COUNT"
    exit 1
fi

echo "Raw FASTQ check passed."
echo


# ================================================================
# STEP 2: CREATE MANIFEST
# ================================================================

echo "================================================================"
echo "STEP 2: Creating QIIME2 paired-end manifest"
echo "================================================================"
echo

printf "sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n" \
    > "$MANIFEST"


for f in "$RAW_DIR"/*_1.fastq.gz
do

    sample=$(basename "$f" _1.fastq.gz)

    reverse="${f/_1.fastq.gz/_2.fastq.gz}"

    if [ ! -f "$reverse" ]; then

        echo "ERROR: Reverse read missing for sample:"
        echo "$sample"

        exit 1

    fi

    printf "%s\t%s\t%s\n" \
        "$sample" \
        "$f" \
        "$reverse" >> "$MANIFEST"

done


echo "Manifest created:"
echo "$MANIFEST"

echo
echo "Number of samples:"
tail -n +2 "$MANIFEST" | wc -l

echo
echo "Manifest preview:"
head "$MANIFEST"

echo


# ================================================================
# STEP 3: IMPORT READS
# ================================================================

echo "================================================================"
echo "STEP 3: Importing paired-end reads into QIIME2"
echo "================================================================"
echo


if [ -f "$QIIME_DIR/demux-paired-end.qza" ]; then

    echo "demux-paired-end.qza already exists."
    echo "Skipping import."

else

    qiime tools import \
        --type 'SampleData[PairedEndSequencesWithQuality]' \
        --input-path "$MANIFEST" \
        --output-path "$QIIME_DIR/demux-paired-end.qza" \
        --input-format PairedEndFastqManifestPhred33V2

    echo
    echo "Import completed."

fi


echo


# ================================================================
# STEP 4: SUMMARIZE RAW READS
# ================================================================

echo "================================================================"
echo "STEP 4: Summarizing raw reads"
echo "================================================================"
echo


if [ -f "$QIIME_DIR/demux-summary.qzv" ]; then

    echo "demux-summary.qzv already exists."
    echo "Skipping."

else

    qiime demux summarize \
        --i-data "$QIIME_DIR/demux-paired-end.qza" \
        --o-visualization "$QIIME_DIR/demux-summary.qzv"

    echo
    echo "Raw read summary created."

fi


echo


# ================================================================
# STEP 5: REMOVE PRIMERS
# ================================================================

echo "================================================================"
echo "STEP 5: Removing V3-V4 primer sequences"
echo "================================================================"
echo

echo "Forward primer:"
echo "CCTACGGGTGGCAGCAG"

echo
echo "Reverse primer:"
echo "GACTACTAGGGTATCTAATCC"

echo


if [ -f "$QIIME_DIR/demux-trimmed.qza" ]; then

    echo "demux-trimmed.qza already exists."
    echo "Skipping primer removal."

else

    qiime cutadapt trim-paired \
        --i-demultiplexed-sequences "$QIIME_DIR/demux-paired-end.qza" \
        --p-front-f CCTACGGGTGGCAGCAG \
        --p-front-r GACTACTAGGGTATCTAATCC \
        --p-error-rate 0.1 \
        --p-overlap 17 \
        --p-cores 4 \
        --o-trimmed-sequences "$QIIME_DIR/demux-trimmed.qza"

    echo
    echo "Primer removal completed."

fi


echo


# ================================================================
# STEP 6: SUMMARIZE TRIMMED READS
# ================================================================

echo "================================================================"
echo "STEP 6: Summarizing primer-trimmed reads"
echo "================================================================"
echo


if [ -f "$QIIME_DIR/demux-trimmed-summary.qzv" ]; then

    echo "demux-trimmed-summary.qzv already exists."
    echo "Skipping."

else

    qiime demux summarize \
        --i-data "$QIIME_DIR/demux-trimmed.qza" \
        --o-visualization "$QIIME_DIR/demux-trimmed-summary.qzv"

    echo
    echo "Trimmed-read summary created."

fi


echo


# ================================================================
# STEP 7: DADA2 DENOISING
# ================================================================

echo "================================================================"
echo "STEP 7: DADA2 denoising"
echo "================================================================"
echo

echo "Forward truncation length: $TRUNC_LEN_F bp"
echo "Reverse truncation length: $TRUNC_LEN_R bp"
echo "Threads: $THREADS"
echo


if [ -f "$QIIME_DIR/feature-table.qza" ] && \
   [ -f "$QIIME_DIR/rep-seqs.qza" ] && \
   [ -f "$QIIME_DIR/denoising-stats.qza" ]; then

    echo "DADA2 outputs already exist."
    echo "Skipping DADA2."

else

    qiime dada2 denoise-paired \
        --i-demultiplexed-seqs "$QIIME_DIR/demux-trimmed.qza" \
        --p-trunc-len-f "$TRUNC_LEN_F" \
        --p-trunc-len-r "$TRUNC_LEN_R" \
        --p-n-threads "$THREADS" \
        --p-n-reads-learn "$N_READS_LEARN" \
        --o-table "$QIIME_DIR/feature-table.qza" \
        --o-representative-sequences "$QIIME_DIR/rep-seqs.qza" \
        --o-denoising-stats "$QIIME_DIR/denoising-stats.qza"

    echo
    echo "DADA2 completed successfully."

fi


echo


# ================================================================
# STEP 8: SUMMARIZE DADA2 OUTPUTS
# ================================================================

echo "================================================================"
echo "STEP 8: Summarizing DADA2 outputs"
echo "================================================================"
echo


if [ ! -f "$QIIME_DIR/feature-table-summary.qzv" ]; then

    qiime feature-table summarize \
        --i-table "$QIIME_DIR/feature-table.qza" \
        --o-visualization "$QIIME_DIR/feature-table-summary.qzv"

else

    echo "Feature table summary already exists."

fi


if [ ! -f "$QIIME_DIR/rep-seqs.qzv" ]; then

    qiime feature-table tabulate-seqs \
        --i-data "$QIIME_DIR/rep-seqs.qza" \
        --o-visualization "$QIIME_DIR/rep-seqs.qzv"

else

    echo "Representative sequence summary already exists."

fi


if [ ! -f "$QIIME_DIR/denoising-stats.qzv" ]; then

    qiime metadata tabulate \
        --m-input-file "$QIIME_DIR/denoising-stats.qza" \
        --o-visualization "$QIIME_DIR/denoising-stats.qzv"

else

    echo "Denoising statistics summary already exists."

fi


echo
echo "DADA2 summaries completed."
echo


# ================================================================
# STEP 9: CHECK SILVA CLASSIFIER
# ================================================================

echo "================================================================"
echo "STEP 9: Checking SILVA classifier"
echo "================================================================"
echo

if [ ! -f "$CLASSIFIER" ]; then

    echo "ERROR: SILVA classifier not found:"
    echo "$CLASSIFIER"

    echo
    echo "Please place the SILVA classifier at:"
    echo "$CLASSIFIER"

    exit 1

fi

echo "SILVA classifier found."
echo


# ================================================================
# STEP 10: TAXONOMIC ASSIGNMENT
# ================================================================

echo "================================================================"
echo "STEP 10: Assigning taxonomy using SILVA 138"
echo "================================================================"
echo


if [ -f "$QIIME_DIR/taxonomy.qza" ]; then

    echo "taxonomy.qza already exists."
    echo "Skipping taxonomic assignment."

else

    qiime feature-classifier classify-sklearn \
        --i-classifier "$CLASSIFIER" \
        --i-reads "$QIIME_DIR/rep-seqs.qza" \
        --p-n-jobs 4 \
        --o-classification "$QIIME_DIR/taxonomy.qza"

    echo
    echo "Taxonomic assignment completed."

fi


# ================================================================
# STEP 11: TAXONOMY VISUALIZATION
# ================================================================

echo "================================================================"
echo "STEP 11: Creating taxonomy visualization"
echo "================================================================"
echo


if [ -f "$QIIME_DIR/taxonomy.qzv" ]; then

    echo "taxonomy.qzv already exists."
    echo "Skipping."

else

    qiime metadata tabulate \
        --m-input-file "$QIIME_DIR/taxonomy.qza" \
        --o-visualization "$QIIME_DIR/taxonomy.qzv"

    echo
    echo "Taxonomy visualization created."

fi


echo


# ================================================================
# STEP 12: REMOVE NON-BACTERIAL FEATURES
# ================================================================

echo "================================================================"
echo "STEP 12: Removing non-bacterial features"
echo "================================================================"
echo

echo "Removing:"
echo "  - Eukaryota"
echo "  - mitochondria"
echo "  - chloroplast"
echo "  - Unassigned"
echo


qiime taxa filter-table \
    --i-table "$QIIME_DIR/feature-table.qza" \
    --i-taxonomy "$QIIME_DIR/taxonomy.qza" \
    --p-exclude "Eukaryota,mitochondria,chloroplast,Unassigned" \
    --p-mode contains \
    --o-filtered-table "$QIIME_DIR/feature-table-bacterial.qza"


echo
echo "Feature table filtering completed."
echo


# ================================================================
# STEP 13: FILTER REPRESENTATIVE SEQUENCES
# ================================================================

echo "================================================================"
echo "STEP 13: Filtering representative sequences"
echo "================================================================"
echo


qiime taxa filter-seqs \
    --i-sequences "$QIIME_DIR/rep-seqs.qza" \
    --i-taxonomy "$QIIME_DIR/taxonomy.qza" \
    --p-exclude "Eukaryota,mitochondria,chloroplast,Unassigned" \
    --p-mode contains \
    --o-filtered-sequences "$QIIME_DIR/rep-seqs-bacterial.qza"


echo
echo "Representative sequences filtered."
echo


# ================================================================
# STEP 14: SUMMARIZE FINAL BACTERIAL FEATURE TABLE
# ================================================================

echo "================================================================"
echo "STEP 14: Summarizing final bacterial feature table"
echo "================================================================"
echo


if [ -f "$METADATA_DIR/midgut_metadata.tsv" ]; then

    qiime feature-table summarize \
        --i-table "$QIIME_DIR/feature-table-bacterial.qza" \
        --m-sample-metadata-file "$METADATA_DIR/midgut_metadata.tsv" \
        --o-visualization "$QIIME_DIR/feature-table-bacterial.qzv"

else

    echo "Metadata file not found:"
    echo "$METADATA_DIR/midgut_metadata.tsv"

    echo
    echo "Creating summary without sample metadata."

    qiime feature-table summarize \
        --i-table "$QIIME_DIR/feature-table-bacterial.qza" \
        --o-visualization "$QIIME_DIR/feature-table-bacterial.qzv"

fi


# ================================================================
# FINAL SUMMARY
# ================================================================

echo
echo
echo "================================================================"
echo "                 PIPELINE COMPLETED!"
echo "================================================================"
echo

echo "Main outputs:"
echo

echo "Raw reads:"
echo "  $QIIME_DIR/demux-paired-end.qza"

echo
echo "Raw quality summary:"
echo "  $QIIME_DIR/demux-summary.qzv"

echo
echo "Primer-trimmed reads:"
echo "  $QIIME_DIR/demux-trimmed.qza"

echo
echo "Trimmed quality summary:"
echo "  $QIIME_DIR/demux-trimmed-summary.qzv"

echo
echo "DADA2 feature table:"
echo "  $QIIME_DIR/feature-table.qza"

echo
echo "DADA2 representative sequences:"
echo "  $QIIME_DIR/rep-seqs.qza"

echo
echo "DADA2 statistics:"
echo "  $QIIME_DIR/denoising-stats.qza"

echo
echo "Taxonomy:"
echo "  $QIIME_DIR/taxonomy.qza"

echo
echo "Taxonomy visualization:"
echo "  $QIIME_DIR/taxonomy.qzv"

echo
echo "FINAL BACTERIAL FEATURE TABLE:"
echo "  $QIIME_DIR/feature-table-bacterial.qza"

echo
echo "FINAL BACTERIAL REPRESENTATIVE SEQUENCES:"
echo "  $QIIME_DIR/rep-seqs-bacterial.qza"

echo
echo "FINAL FEATURE TABLE SUMMARY:"
echo "  $QIIME_DIR/feature-table-bacterial.qzv"

echo
echo "================================================================"
echo "                         DONE"
echo "================================================================"

# ================================================================
# STEP 15: EXPORT DATA FOR CONTAMINANT ANALYSIS
# ================================================================

echo "================================================================"
echo "STEP 15: Exporting data for contaminant analysis"
echo "================================================================"

EXPORT_DIR="$PROJECT/decontamination"

mkdir -p "$EXPORT_DIR"

qiime tools export \
    --input-path "$QIIME_DIR/feature-table-bacterial.qza" \
    --output-path "$EXPORT_DIR/feature-table"

qiime tools export \
    --input-path "$QIIME_DIR/taxonomy.qza" \
    --output-path "$EXPORT_DIR/taxonomy"

qiime tools export \
    --input-path "$QIIME_DIR/rep-seqs-bacterial.qza" \
    --output-path "$EXPORT_DIR/rep-seqs"

echo
echo "Export completed."
echo "Files available in:"
echo "$EXPORT_DIR"