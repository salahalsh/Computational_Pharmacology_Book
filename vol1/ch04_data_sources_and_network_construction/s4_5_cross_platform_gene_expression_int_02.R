# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.2 Data Harmonization Strategies > Cross-Platform Gene Expression Integration
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(sva)

# Treat platform as batch
platform <- c(rep("RNAseq", ncol(rnaseq_tpm)), rep("Microarray", ncol(microarray_norm)))
condition <- c(rnaseq_metadata$condition, microarray_metadata$condition)

# Combine
combined <- cbind(log2(rnaseq_tpm + 1), microarray_norm)  # Assume microarray already log2

# Combat with condition as covariate
mod <- model.matrix(~ condition)
harmonized <- ComBat(dat = combined, batch = platform, mod = mod, par.prior = TRUE)

# Split
rnaseq_harmonized <- harmonized[, 1:ncol(rnaseq_tpm)]
microarray_harmonized <- harmonized[, (ncol(rnaseq_tpm)+1):ncol(combined)]
