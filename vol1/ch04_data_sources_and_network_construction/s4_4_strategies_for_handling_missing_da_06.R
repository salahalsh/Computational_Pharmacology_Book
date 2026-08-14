# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.4 Missing Data Handling > Strategies for Handling Missing Data
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(mice)

# Multiple imputation (m = 5 datasets)
imputed_data <- mice(t(data), m = 5, method = "pmm", maxit = 50, seed = 500)

# Fit model to each imputed dataset
fits <- with(imputed_data, lm(outcome ~ predictor1 + predictor2))

# Pool results
pooled <- pool(fits)
summary(pooled)
