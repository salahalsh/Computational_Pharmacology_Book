# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.1 Correlation-Based Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Calculate p-values for correlations
n <- nrow(data_norm)
t_stat <- cor_matrix * sqrt((n-2) / (1 - cor_matrix^2))
p_values <- 2 * pt(-abs(t_stat), df = n-2)

# FDR correction
library(qvalue)
q_values <- p.adjust(p_values[upper.tri(p_values)], method = "BH")

# Threshold by FDR < 0.05
sig_indices <- which(q_values < 0.05)
# Convert back to adjacency matrix
