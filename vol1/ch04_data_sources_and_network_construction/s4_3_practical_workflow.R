# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.1 Correlation-Based Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Load data (rows = samples, columns = features)
data <- read.csv("expression_matrix.csv", row.names = 1)

# Filter low-variance features (optional but recommended)
library(genefilter)
data_filtered <- data[, apply(data, 2, var) > quantile(apply(data, 2, var), 0.5)]

# Normalize if needed
library(DESeq2)
data_norm <- log2(data_filtered + 1)  # Log transformation
