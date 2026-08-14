# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.2 Data Harmonization Strategies > Multi-Omics Harmonization
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Step 1: Normalize within each omics
# Transcriptomics: VST transformation
library(DESeq2)
dds <- DESeqDataSetFromMatrix(transcriptome, colData = metadata, design = ~ 1)
vsd <- vst(dds, blind = TRUE)
trans_normalized <- assay(vsd)

# Proteomics: Log2 + median normalization
prot_log <- log2(proteome)
prot_medians <- apply(prot_log, 2, median, na.rm = TRUE)
prot_normalized <- sweep(prot_log, 2, prot_medians, "-")

# Metabolomics: Log2 + PQN
metab_log <- log2(metabolome)
reference <- apply(metab_log, 1, median, na.rm = TRUE)
quotients <- metab_log / reference
dilution_factors <- apply(quotients, 2, median, na.rm = TRUE)
metab_normalized <- sweep(metab_log, 2, dilution_factors, "/")

# Step 2: Z-score transformation to common scale
trans_zscores <- t(scale(t(trans_normalized)))
prot_zscores <- t(scale(t(prot_normalized)))
metab_zscores <- t(scale(t(metab_normalized)))

# Step 3: Concatenate (genes, proteins, metabolites as features)
# Ensure sample names match
all_features <- rbind(trans_zscores, prot_zscores, metab_zscores)

# Now can compute correlations across omics layers
cor_matrix <- cor(t(all_features), use = "pairwise.complete.obs")
