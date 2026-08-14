# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.2 Data Harmonization Strategies > Cross-Platform Gene Expression Integration
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Use samples measured on both platforms to learn transformation
# Assume: overlap_genes measured on both RNA-seq and microarray for same samples

library(limma)

# Common genes between platforms
common_genes <- intersect(rownames(rnaseq_tpm), rownames(microarray_norm))

# Subset to common genes
rnaseq_common <- rnaseq_tpm[common_genes, ]
microarray_common <- microarray_norm[common_genes, ]

# Fit linear model: microarray ~ rnaseq (for overlapping samples)
# Then apply to transform RNA-seq to microarray scale
# Simplified example (in practice, use more sophisticated methods)
lm_fit <- lm(as.vector(microarray_common) ~ as.vector(log2(rnaseq_common + 1)))

# Transform all RNA-seq to microarray scale
rnaseq_transformed <- matrix(predict(lm_fit, newdata = data.frame(x = as.vector(log2(rnaseq_tpm + 1)))),
                               nrow = nrow(rnaseq_tpm), ncol = ncol(rnaseq_tpm))
rownames(rnaseq_transformed) <- rownames(rnaseq_tpm)
colnames(rnaseq_transformed) <- colnames(rnaseq_tpm)

# Combine
combined <- cbind(rnaseq_transformed, microarray_norm)
