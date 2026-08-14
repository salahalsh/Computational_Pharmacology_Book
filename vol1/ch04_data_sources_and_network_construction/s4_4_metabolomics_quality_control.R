# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.1 Quality Control Principles > Metabolomics Quality Control
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(MetaboAnalystR)

# Load peak table
peaks <- read.csv("peak_table.csv", row.names = 1)

# Visualize drift using QC samples
qc_indices <- which(grepl("QC", colnames(peaks)))
qc_peaks <- peaks[, qc_indices]

# Plot QC sample intensities over injection order
for (i in 1:min(10, nrow(qc_peaks))) {
  plot(qc_indices, qc_peaks[i, ], type = "b", main = paste("Feature", i))
}

# LOESS drift correction
drift_corrected <- PerformDriftCorrection(peaks, qc_indices, method = "loess", span = 0.3)
