# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.6 Integration Across Preprocessing Steps > Recommended Workflows
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# 1. Load peak table
peaks <- read.csv("peak_table.csv", row.names = 1)

# 2. Remove blanks, identify features to remove
blank_indices <- grep("Blank", colnames(peaks))
sample_indices <- setdiff(1:ncol(peaks), blank_indices)

blank_mean <- rowMeans(peaks[, blank_indices], na.rm = TRUE)
sample_mean <- rowMeans(peaks[, sample_indices], na.rm = TRUE)
peaks_filtered <- peaks[blank_mean / sample_mean < 0.3, sample_indices]

# 3. Missing value imputation (kNN for MAR)
library(impute)
peaks_imputed <- impute.knn(as.matrix(peaks_filtered), k = 10)$data

# 4. Normalization (PQN)
reference <- apply(peaks_imputed, 1, median)
quotients <- peaks_imputed / reference
dilution_factors <- apply(quotients, 2, median)
peaks_pqn <- sweep(peaks_imputed, 2, dilution_factors, "/")

# 5. Log transformation
peaks_log <- log2(peaks_pqn)

# 6. Batch correction (Combat)
library(sva)
peaks_combat <- ComBat(peaks_log, batch = metadata$batch, mod = model.matrix(~ condition, metadata))

# 7. Pareto scaling (optional, for PCA)
peaks_pareto <- apply(peaks_combat, 1, function(x) (x - mean(x)) / sqrt(sd(x)))
peaks_pareto <- t(peaks_pareto)

# 8. PCA
library(FactoMineR)
pca <- PCA(t(peaks_pareto), graph = FALSE)
plot(pca, choix = "ind")

# 9. Differential metabolite analysis
library(limma)
design <- model.matrix(~ condition, metadata)
fit <- lmFit(peaks_combat, design)
fit <- eBayes(fit)
results <- topTable(fit, coef = 2, number = Inf)
