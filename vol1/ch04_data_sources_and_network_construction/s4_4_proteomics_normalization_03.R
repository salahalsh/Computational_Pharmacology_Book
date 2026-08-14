# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.2 Normalization Methods > Proteomics Normalization
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(preprocessCore)

# Quantile normalization
quant_norm <- normalize.quantiles(as.matrix(protein_intensities))
colnames(quant_norm) <- colnames(protein_intensities)
rownames(quant_norm) <- rownames(protein_intensities)
