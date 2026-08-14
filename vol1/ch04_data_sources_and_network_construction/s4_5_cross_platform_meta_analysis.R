# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.4 Cross-Study Integration and Meta-Analysis > Cross-Platform Meta-Analysis
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Study 1: RNA-seq (TPM)
study1_zscores <- t(scale(t(log2(study1_tpm + 1))))

# Study 2: Microarray (normalized intensities)
study2_zscores <- t(scale(t(study2_normalized)))

# For each gene, meta-analyze Z-scores
# Simplified: Take mean Z-score (assumes equal weights)
common_genes <- intersect(rownames(study1_zscores), rownames(study2_zscores))
meta_zscores <- (study1_zscores[common_genes, ] + study2_zscores[common_genes, ]) / 2
