# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.2 Data Harmonization Strategies > Cross-Platform Proteomics Integration
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# TMT: relative quantification (ratios to reference)
# LFQ: absolute quantification (intensities)

# Option 1: Convert both to Z-scores (feature-wise normalization)
tmt_zscores <- t(scale(t(tmt_data)))  # Z-score per protein
lfq_zscores <- t(scale(t(lfq_data)))

combined_zscores <- cbind(tmt_zscores, lfq_zscores)

# Option 2: Median of ratios normalization
library(DESeq2)
# Treat as count-like data (if appropriate)
# Use DESeq2 size factors

# Option 3: Reference-based normalization
# Use common reference samples (if available)
ref_proteins <- intersect(rownames(tmt_data), rownames(lfq_data))
tmt_ref <- rowMedians(tmt_data[ref_proteins, ], na.rm = TRUE)
lfq_ref <- rowMedians(lfq_data[ref_proteins, ], na.rm = TRUE)

# Normalize to reference
tmt_norm <- sweep(tmt_data[ref_proteins, ], 1, tmt_ref, "-")
lfq_norm <- sweep(lfq_data[ref_proteins, ], 1, lfq_ref, "-")

# Combine
combined_norm <- cbind(tmt_norm, lfq_norm)
