# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.4 Cross-Study Integration and Meta-Analysis > Handling Study-Specific Effects
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(metafor)

# Random effects (recommended for most cases)
meta_random <- rma(yi = logFC_values, sei = SE_values, method = "REML")

# Fixed effects
meta_fixed <- rma(yi = logFC_values, sei = SE_values, method = "FE")

# Test for heterogeneity
# I² statistic: % of variability due to heterogeneity (not sampling error)
# I² > 50% suggests substantial heterogeneity → use random effects
