# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.4 Missing Data Handling > Strategies for Handling Missing Data
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Remove features with > 50% missing
missing_pct <- apply(data, 1, function(x) sum(is.na(x)) / length(x))
data_filtered <- data[missing_pct < 0.5, ]

# Remove samples with > 30% missing
missing_pct_samples <- apply(data, 2, function(x) sum(is.na(x)) / length(x))
data_filtered <- data[, missing_pct_samples < 0.3]
