# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.2 Normalization Methods > Metabolomics Normalization
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(ropls)

# PQN
metabolites <- read.csv("metabolomics.csv", row.names = 1)
reference <- apply(metabolites, 1, median, na.rm = TRUE)

quotients <- metabolites / reference
dilution_factors <- apply(quotients, 2, median, na.rm = TRUE)
pqn_norm <- sweep(metabolites, 2, dilution_factors, "/")
