# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Gene ID Conversion
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(biomaRt)

# Connect to Ensembl
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Convert Ensembl IDs to Gene Symbols
ensembl_ids <- c("ENSG00000141510", "ENSG00000157764", "ENSG00000171862")
conversion <- getBM(attributes = c("ensembl_gene_id", "external_gene_name", "entrezgene_id"),
                     filters = "ensembl_gene_id",
                     values = ensembl_ids,
                     mart = ensembl)
print(conversion)
#   ensembl_gene_id external_gene_name entrezgene_id
#   ENSG00000141510              TP53          7157
#   ENSG00000157764              BRAF           673
#   ENSG00000171862              PTEN          5728
