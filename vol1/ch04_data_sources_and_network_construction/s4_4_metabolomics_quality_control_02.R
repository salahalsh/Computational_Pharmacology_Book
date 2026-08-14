# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.1 Quality Control Principles > Metabolomics Quality Control
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Identify features in blanks
blank_indices <- which(grepl("Blank", colnames(peaks)))
blank_mean <- rowMeans(peaks[, blank_indices], na.rm = TRUE)
sample_mean <- rowMeans(peaks[, -blank_indices], na.rm = TRUE)

# Remove features with blank/sample ratio > 0.3
to_remove <- which(blank_mean / sample_mean > 0.3)
peaks_cleaned <- peaks[-to_remove, ]
