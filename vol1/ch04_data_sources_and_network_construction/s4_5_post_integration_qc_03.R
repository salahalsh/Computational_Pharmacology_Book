# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.6 Quality Control for Integrated Datasets > Post-Integration QC
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(cluster)

# Silhouette coefficient: How well samples cluster by condition (not study)
dist_matrix <- dist(t(integrated_data))
silhouette_condition <- silhouette(as.numeric(factor(metadata$condition)), dist_matrix)

mean_sil_condition <- mean(silhouette_condition[, 3])
cat("Mean silhouette (by condition):", mean_sil_condition, "\n")

# Mean silhouette > 0.5: good separation by condition
# Mean silhouette < 0.25: poor separation, integration may have failed
