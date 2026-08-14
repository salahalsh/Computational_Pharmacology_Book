# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.3 Batch Effect Detection and Correction > Batch Effect Correction
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(RUVSeq)

# RUVg: using negative control genes (known not to be DE)
controls <- c("ACTB", "GAPDH", "HPRT1")  # Housekeeping genes
seqRUVg <- RUVg(counts, controls, k = 2)  # k = number of factors to remove
corrected_counts <- seqRUVg$normalizedCounts

# RUVs: using replicate samples
seqRUVs <- RUVs(counts, genes = rownames(counts), k = 2, 
                scIdx = makeGroups(metadata$condition), 
                isLog = FALSE)
