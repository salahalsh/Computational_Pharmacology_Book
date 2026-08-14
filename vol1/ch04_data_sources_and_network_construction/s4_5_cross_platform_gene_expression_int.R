# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.2 Data Harmonization Strategies > Cross-Platform Gene Expression Integration
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(preprocessCore)

# Assume: rnaseq_tpm = RNA-seq TPM values, microarray_norm = normalized microarray intensities
# Both matrices: genes × samples

# Combine datasets
combined <- cbind(rnaseq_tpm, microarray_norm)

# Quantile normalize
combined_qnorm <- normalize.quantiles(as.matrix(combined))
rownames(combined_qnorm) <- rownames(combined)
colnames(combined_qnorm) <- colnames(combined)

# Split back
rnaseq_harmonized <- combined_qnorm[, 1:ncol(rnaseq_tpm)]
microarray_harmonized <- combined_qnorm[, (ncol(rnaseq_tpm)+1):ncol(combined)]
