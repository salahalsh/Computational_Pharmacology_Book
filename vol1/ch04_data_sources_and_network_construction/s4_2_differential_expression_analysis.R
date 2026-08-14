# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.2 Omics Data Integration > 4.2.2 Transcriptomics: RNA-seq and Expression Profiling > Differential Expression Analysis
# Source file: section_4_2_omics_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# DESeq2 example
dds <- DESeqDataSetFromMatrix(countData = counts, colData = metadata, design = ~ condition)
dds <- DESeq(dds)
results <- results(dds, contrast = c("condition", "treated", "control"))
# Filter: padj < 0.05, |log2FoldChange| > 1
DE_genes <- subset(results, padj < 0.05 & abs(log2FoldChange) > 1)
