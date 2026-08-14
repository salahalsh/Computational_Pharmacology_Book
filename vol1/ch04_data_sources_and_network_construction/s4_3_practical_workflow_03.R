# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.1 Correlation-Based Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Absolute correlation ≥ 0.7
threshold <- 0.7
adj_matrix <- ifelse(abs(cor_matrix) >= threshold, 1, 0)
diag(adj_matrix) <- 0  # Remove self-loops
