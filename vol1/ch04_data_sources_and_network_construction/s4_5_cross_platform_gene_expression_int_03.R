# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.2 Data Harmonization Strategies > Cross-Platform Gene Expression Integration
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Convert both to ranks (non-parametric)
rnaseq_ranks <- apply(rnaseq_tpm, 2, rank)
microarray_ranks <- apply(microarray_norm, 2, rank)

# Now comparable (same scale: 1 to number of genes)
combined_ranks <- cbind(rnaseq_ranks, microarray_ranks)

# Use ranks for downstream analysis (correlations, etc.)
cor_matrix <- cor(t(combined_ranks), method = "spearman")
