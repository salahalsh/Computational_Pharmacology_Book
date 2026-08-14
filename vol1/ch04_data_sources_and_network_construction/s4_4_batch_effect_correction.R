# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.3 Batch Effect Detection and Correction > Batch Effect Correction
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(sva)

# Combat correction
batch <- metadata$batch
condition <- model.matrix(~ condition, data = metadata)  # Preserve biological variation

combat_corrected <- ComBat(dat = log2(counts + 1), 
                            batch = batch, 
                            mod = condition,
                            par.prior = TRUE,  # Parametric adjustment
                            prior.plots = FALSE)
