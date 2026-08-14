# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.5 Data Transformation > Common Transformations
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Log2 transformation (add pseudocount to avoid log(0))
log_data <- log2(counts + 1)

# Natural log
ln_data <- log(counts + 1)

# Log10
log10_data <- log10(counts + 1)
