# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.1 Correlation-Based Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Pearson correlation
cor_matrix <- cor(data_norm, method = "pearson")

# Spearman correlation (more robust)
cor_matrix <- cor(data_norm, method = "spearman")

# Partial correlation (using ppcor package)
library(ppcor)
pcor_result <- pcor(data_norm)
cor_matrix <- pcor_result$estimate
