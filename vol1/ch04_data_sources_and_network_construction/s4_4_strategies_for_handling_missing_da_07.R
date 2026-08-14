# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.4 Missing Data Handling > Strategies for Handling Missing Data
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Impute with minimum detected value (assumes missing = below detection)
min_val <- min(data, na.rm = TRUE)
data_imputed <- data
data_imputed[is.na(data_imputed)] <- min_val * 0.5  # Half of minimum
