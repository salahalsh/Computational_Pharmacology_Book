# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.2 Normalization Methods > RNA-seq Normalization
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Calculate RPKM
gene_lengths <- read.csv("gene_lengths.csv", row.names = 1)  # Gene ID → length
total_reads <- colSums(counts)

rpkm <- t(t(counts / gene_lengths$length) / total_reads) * 1e9
