# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.4 Cross-Study Integration and Meta-Analysis > Meta-Analysis Approaches
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(metafor)

# Assume: Each study reports log2FC and standard error for each gene
# study1_results, study2_results, study3_results (data frames with: gene, logFC, SE)

# For a specific gene (e.g., "TP53")
gene <- "TP53"
logFC_values <- c(
  study1_results$logFC[study1_results$gene == gene],
  study2_results$logFC[study2_results$gene == gene],
  study3_results$logFC[study3_results$gene == gene]
)
SE_values <- c(
  study1_results$SE[study1_results$gene == gene],
  study2_results$SE[study2_results$gene == gene],
  study3_results$SE[study3_results$gene == gene]
)

# Random-effects meta-analysis
meta_result <- rma(yi = logFC_values, sei = SE_values, method = "REML")

# Meta-analysis log2FC
meta_logFC <- meta_result$beta
meta_pval <- meta_result$pval

# Repeat for all genes
