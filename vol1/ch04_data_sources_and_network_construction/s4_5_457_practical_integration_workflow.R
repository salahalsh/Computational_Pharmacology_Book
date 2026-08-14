# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.7 Practical Integration Workflow
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Scenario: Integrate public RNA-seq (GEO) + in-house RNA-seq for drug response

# ============ STEP 1: Download Public Data ============
library(GEOquery)

# Download GEO dataset
gse <- getGEO("GSE12345", GSEMatrix = TRUE)
public_expr <- exprs(gse[[1]])  # Expression matrix
public_pheno <- pData(gse[[1]]) # Metadata

# ============ STEP 2: Load In-House Data ============
inhouse_counts <- read.csv("inhouse_counts.csv", row.names = 1)
inhouse_metadata <- read.csv("inhouse_metadata.csv")

# ============ STEP 3: Normalize Each Dataset ============
# Public data (microarray): already normalized in GEO
public_norm <- public_expr

# In-house (RNA-seq): DESeq2 normalization
library(DESeq2)
dds_inhouse <- DESeqDataSetFromMatrix(inhouse_counts, 
                                       colData = inhouse_metadata, 
                                       design = ~ 1)
dds_inhouse <- estimateSizeFactors(dds_inhouse)
inhouse_norm <- log2(counts(dds_inhouse, normalized = TRUE) + 1)

# ============ STEP 4: ID Conversion ============
# Public: probe IDs → gene symbols
library(annotate)
library(hgu133plus2.db)  # Adjust to array platform

probe_ids <- rownames(public_norm)
gene_symbols_public <- getSYMBOL(probe_ids, "hgu133plus2.db")
public_norm_mapped <- public_norm[!is.na(gene_symbols_public), ]
rownames(public_norm_mapped) <- gene_symbols_public[!is.na(gene_symbols_public)]

# In-house: Ensembl IDs → gene symbols
library(org.Hs.eg.db)
symbols_inhouse <- mapIds(org.Hs.eg.db, keys = rownames(inhouse_norm),
                           column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
inhouse_norm_mapped <- inhouse_norm[!is.na(symbols_inhouse), ]
rownames(inhouse_norm_mapped) <- symbols_inhouse[!is.na(symbols_inhouse)]

# ============ STEP 5: Find Common Genes ============
common_genes <- intersect(rownames(public_norm_mapped), rownames(inhouse_norm_mapped))
cat("Common genes:", length(common_genes), "\n")

public_subset <- public_norm_mapped[common_genes, ]
inhouse_subset <- inhouse_norm_mapped[common_genes, ]

# ============ STEP 6: Combine Data ============
combined <- cbind(public_subset, inhouse_subset)

# ============ STEP 7: Batch Correction ============
library(sva)

# Create metadata for combined dataset
combined_metadata <- data.frame(
  sample = colnames(combined),
  batch = c(rep("Public", ncol(public_subset)), rep("InHouse", ncol(inhouse_subset))),
  condition = c(public_pheno$condition, inhouse_metadata$condition)  # Adjust column names
)

# ComBat
mod <- model.matrix(~ condition, data = combined_metadata)
combined_corrected <- ComBat(combined, batch = combined_metadata$batch, mod = mod)

# ============ STEP 8: QC Post-Integration ============
# PCA
pca <- prcomp(t(combined_corrected), scale. = TRUE)
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  batch = combined_metadata$batch,
  condition = combined_metadata$condition
)

library(ggplot2)
ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, shape = batch)) +
  geom_point(size = 3) +
  theme_bw() +
  ggtitle("Post-Integration PCA")

# ============ STEP 9: Save Integrated Dataset ============
write.csv(combined_corrected, "integrated_expression.csv")
write.csv(combined_metadata, "integrated_metadata.csv", row.names = FALSE)

# ============ STEP 10: Network Construction ============
# Now ready for network construction (Chapter 4.3 methods)
