# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.2 Normalization Methods > RNA-seq Normalization
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(edgeR)

# Create DGEList object
dge <- DGEList(counts = counts)

# Calculate normalization factors
dge <- calcNormFactors(dge, method = "TMM")

# Normalized counts for visualization
norm_counts <- cpm(dge, normalized.lib.sizes = TRUE, log = TRUE)

# For differential expression
design <- model.matrix(~ group)
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)
results <- glmQLFTest(fit)
