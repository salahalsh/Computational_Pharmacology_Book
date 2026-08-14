# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.6 Integration Across Preprocessing Steps > Recommended Workflows
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# 1. Load MaxQuant output
proteins <- read.csv("proteinGroups.txt", sep = "\t")

# 2. Filter contaminants, reverse hits
proteins <- proteins[proteins$Potential.contaminant != "+", ]
proteins <- proteins[proteins$Reverse != "+", ]

# 3. Extract LFQ intensities
lfq_cols <- grep("LFQ.intensity", colnames(proteins))
lfq_data <- proteins[, lfq_cols]
rownames(lfq_data) <- proteins$Protein.IDs

# 4. Log2 transform
lfq_log <- log2(lfq_data)

# 5. Filter: remove proteins with > 50% missing
missing_pct <- apply(lfq_log, 1, function(x) sum(is.na(x)) / length(x))
lfq_filtered <- lfq_log[missing_pct < 0.5, ]

# 6. Imputation (MinProb for MNAR)
library(DEP)
lfq_imputed <- impute(lfq_filtered, fun = "MinProb", q = 0.01)

# 7. Normalization (VSN)
library(vsn)
lfq_vsn <- justvsn(2^lfq_imputed)  # VSN expects linear scale

# 8. Batch correction if needed
library(sva)
batch <- metadata$batch
mod <- model.matrix(~ condition, metadata)
lfq_combat <- ComBat(lfq_vsn, batch = batch, mod = mod)

# 9. PCA QC
pca <- prcomp(t(lfq_combat), scale. = TRUE)
plot(pca$x[,1:2])

# 10. Differential expression
library(limma)
design <- model.matrix(~ condition, metadata)
fit <- lmFit(lfq_combat, design)
fit <- eBayes(fit)
results <- topTable(fit, coef = 2, number = Inf)
