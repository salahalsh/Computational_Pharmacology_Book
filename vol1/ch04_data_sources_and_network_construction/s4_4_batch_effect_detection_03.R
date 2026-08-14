# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.3 Batch Effect Detection and Correction > Batch Effect Detection
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Test if batch explains variance beyond biology
library(limma)

design <- model.matrix(~ condition + batch, data = metadata)
fit <- lmFit(log2(counts + 1), design)
# Check coefficients for batch terms
