# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.5 Data Transformation > Common Transformations
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Rank transformation (non-parametric)
rank_data <- apply(data, 2, rank)

# Quantile normalization followed by rank transformation
library(preprocessCore)
quant_norm <- normalize.quantiles(as.matrix(data))
rank_quant <- apply(quant_norm, 2, rank)
