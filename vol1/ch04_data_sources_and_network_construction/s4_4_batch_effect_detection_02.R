# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.3 Batch Effect Detection and Correction > Batch Effect Detection
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Principal Variance Component Analysis (PVCA)
library(pvca)

pvcaObj <- pvcaBatchAssess(counts, metadata[, c("batch", "condition", "age", "sex")], threshold = 0.6)
barplot(pvcaObj$dat, las = 2, main = "Variance Explained by Each Factor")
# If "batch" explains > 10% variance → significant batch effect
