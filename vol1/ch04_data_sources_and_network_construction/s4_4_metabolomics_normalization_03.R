# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.2 Normalization Methods > Metabolomics Normalization
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Using spiked-in standards
internal_std_intensity <- metabolites["13C-glucose", ]
is_norm <- sweep(metabolites, 2, internal_std_intensity / median(internal_std_intensity), "/")
