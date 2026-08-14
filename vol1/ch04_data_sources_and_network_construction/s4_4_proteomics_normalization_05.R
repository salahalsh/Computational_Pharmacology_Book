# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.2 Normalization Methods > Proteomics Normalization
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# If you spiked in known amounts of proteins
internal_standards <- c("PROT1", "PROT2", "PROT3")
is_intensities <- protein_intensities[internal_standards, ]
is_factors <- colMeans(is_intensities, na.rm = TRUE)
is_norm <- sweep(protein_intensities, 2, is_factors / median(is_factors), "/")
