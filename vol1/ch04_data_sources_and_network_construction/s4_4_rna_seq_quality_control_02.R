# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.1 Quality Control Principles > RNA-seq Quality Control
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(edgeR)
library(ggplot2)

# Load count matrix
counts <- read.csv("counts.csv", row.names = 1)

# Calculate library sizes
lib_sizes <- colSums(counts)
barplot(lib_sizes, las = 2, main = "Library Sizes")
# Flag samples with lib_size < 0.5× median or > 2× median

# Calculate percentage of reads in top genes
top_gene_pct <- apply(counts, 2, function(x) sum(sort(x, decreasing = TRUE)[1:10]) / sum(x) * 100)
barplot(top_gene_pct, las = 2, main = "% Reads in Top 10 Genes")
# Flag if > 50% (indicates poor library complexity)

# PCA to detect outliers
library(DESeq2)
dds <- DESeqDataSetFromMatrix(counts, colData = metadata, design = ~ condition)
vsd <- vst(dds, blind = TRUE)  # Variance stabilizing transformation
plotPCA(vsd, intgroup = "condition")
# Outliers: samples far from their group
