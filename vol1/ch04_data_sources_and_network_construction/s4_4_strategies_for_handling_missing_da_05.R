# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.4 Missing Data Handling > Strategies for Handling Missing Data
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(missForest)

# Random Forest imputation
imputed_result <- missForest(t(data), maxiter = 10, ntree = 100)
data_imputed <- t(imputed_result$ximp)

# Check imputation error
imputed_result$OOBerror  # Out-of-bag error estimate
