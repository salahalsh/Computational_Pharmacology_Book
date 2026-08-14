# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.1 Quality Control Principles > Proteomics Quality Control
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(MSstats)

# Load quantification data
quant_data <- read.csv("peptides.csv")

# Missing value analysis
missing_pct <- apply(quant_data, 2, function(x) sum(is.na(x)) / length(x) * 100)
barplot(missing_pct, las = 2, main = "Missing Values (%)")
# Flag samples with > 50% missing

# Coefficient of variation (CV) in QC samples
qc_samples <- quant_data[, grepl("QC", colnames(quant_data))]
cv_proteins <- apply(qc_samples, 1, function(x) sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE) * 100)
hist(cv_proteins, breaks = 50, main = "CV of Proteins in QC Samples")
# Target: Median CV < 20%

# PCA
library(FactoMineR)
pca_result <- PCA(t(quant_data), graph = FALSE)
plot(pca_result, choix = "ind", label = "all")
# QC samples should cluster tightly
