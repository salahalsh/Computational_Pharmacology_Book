# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.6 Integration Across Preprocessing Steps > Recommended Workflows
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# 1. QC: FastQC → MultiQC → flagging low-quality samples
# 2. Alignment: STAR/HISAT2
# 3. Quantification: featureCounts/RSEM
# 4. Load counts
counts <- read.csv("counts.csv", row.names = 1)

# 5. Filter low counts
keep <- rowSums(counts >= 10) >= 3  # ≥ 10 reads in ≥ 3 samples
counts_filtered <- counts[keep, ]

# 6. Create DESeq2 object
library(DESeq2)
dds <- DESeqDataSetFromMatrix(counts_filtered, colData = metadata, design = ~ batch + condition)

# 7. Normalization (RLE via estimateSizeFactors)
dds <- estimateSizeFactors(dds)

# 8. Batch effect correction (include in model, not removeBatchEffect for DE)
# Already in design: ~ batch + condition

# 9. Transformation for visualization
vsd <- vst(dds, blind = FALSE)

# 10. PCA QC check
plotPCA(vsd, intgroup = c("batch", "condition"))

# 11. Differential expression
dds <- DESeq(dds)
results <- results(dds)

# 12. For network construction: use normalized counts
norm_counts <- counts(dds, normalized = TRUE)
