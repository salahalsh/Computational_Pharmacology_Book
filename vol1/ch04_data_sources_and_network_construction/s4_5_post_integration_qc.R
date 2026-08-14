# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.6 Quality Control for Integrated Datasets > Post-Integration QC
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(ggplot2)

# PCA on integrated data
pca <- prcomp(t(integrated_data), scale. = TRUE)

pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  study = metadata$study,
  condition = metadata$condition
)

# Visualize
ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, shape = study)) +
  geom_point(size = 3) +
  theme_bw() +
  labs(title = "Post-Integration PCA", 
       subtitle = "Samples should cluster by condition, not study")

# Good integration: PC1 separates conditions, not studies
# Bad integration: PC1 separates studies (batch effect remains)
