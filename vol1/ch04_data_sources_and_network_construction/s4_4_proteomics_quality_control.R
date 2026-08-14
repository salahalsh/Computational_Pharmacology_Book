# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.1 Quality Control Principles > Proteomics Quality Control
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(MSnbase)

# Load raw MS data
raw_data <- readMSData("sample.mzML", mode = "onDisk")

# Check total ion current (TIC)
tic <- tic(raw_data)
plot(tic, type = "l", main = "Total Ion Current")
# Should be stable, no sudden drops

# Base peak chromatogram
bpc <- chromatogram(raw_data, aggregationFun = "max")
plot(bpc, main = "Base Peak Chromatogram")

# m/z accuracy
ppm_errors <- calculatePPM(observed_mz, theoretical_mz)
hist(ppm_errors, breaks = 50, main = "Mass Accuracy (ppm)")
# Target: 95% within ±5 ppm
