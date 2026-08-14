# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.4 Cross-Study Integration and Meta-Analysis > Public Database Integration
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(TCGAbiolinks)
library(recount3)

# Download TCGA data (cancer samples)
query_tcga <- GDCquery(project = "TCGA-BRCA", 
                        data.category = "Transcriptome Profiling",
                        data.type = "Gene Expression Quantification")
GDCdownload(query_tcga)
tcga_data <- GDCprepare(query_tcga)

# Download GTEx data (normal tissue)
gtex_rse <- recount3::create_rse_manual(
  project = "GTEX",
  type = "gene"
)

# Harmonize: Both to TPM
tcga_tpm <- assay(tcga_data, "tpm_unstrand")
gtex_tpm <- assay(gtex_rse, "TPM")  # May need custom calculation

# Map to common gene IDs
# Combine
combined_data <- cbind(tcga_tpm, gtex_tpm)

# Batch correction
library(sva)
batch <- c(rep("TCGA", ncol(tcga_tpm)), rep("GTEx", ncol(gtex_tpm)))
condition <- c(rep("Cancer", ncol(tcga_tpm)), rep("Normal", ncol(gtex_tpm)))
mod <- model.matrix(~ condition)
combined_corrected <- ComBat(log2(combined_data + 1), batch = batch, mod = mod)
