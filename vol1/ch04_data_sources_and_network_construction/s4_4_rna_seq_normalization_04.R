# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.2 Normalization Methods > RNA-seq Normalization
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(DESeq2)

# Create DESeqDataSet
dds <- DESeqDataSetFromMatrix(countData = counts, 
                                colData = metadata, 
                                design = ~ condition)

# Estimate size factors (RLE normalization)
dds <- estimateSizeFactors(dds)
sizeFactors(dds)  # View size factors

# Normalized counts
norm_counts <- counts(dds, normalized = TRUE)

# Differential expression
dds <- DESeq(dds)
results <- results(dds)
