# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.6 Quality Control for Integrated Datasets > Post-Integration QC
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(pheatmap)

# Sample-sample correlation
cor_matrix <- cor(integrated_data, use = "pairwise.complete.obs")

# Annotation
annotation_col <- data.frame(
  Study = metadata$study,
  Condition = metadata$condition,
  row.names = colnames(integrated_data)
)

pheatmap(cor_matrix, 
         annotation_col = annotation_col,
         show_rownames = FALSE,
         show_colnames = FALSE,
         main = "Sample Correlation Heatmap")

# Good: Samples from same condition cluster together regardless of study
