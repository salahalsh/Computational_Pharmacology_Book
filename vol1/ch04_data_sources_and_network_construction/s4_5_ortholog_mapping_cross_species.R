# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Ortholog Mapping (Cross-Species)
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(biomaRt)

# Human mart
human <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Mouse mart
mouse <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")

# Get mouse gene IDs
mouse_genes <- c("ENSMUSG00000059552", "ENSMUSG00000041147", "ENSMUSG00000020122")

# Convert to human orthologs
orthologs <- getLDS(attributes = c("ensembl_gene_id", "external_gene_name"),
                     filters = "ensembl_gene_id",
                     values = mouse_genes,
                     mart = mouse,
                     attributesL = c("ensembl_gene_id", "external_gene_name"),
                     martL = human)

print(orthologs)
#   Gene.stable.ID Gene.name Gene.stable.ID.1 Gene.name.1
#   ENSMUSG00000059552      Tp53    ENSG00000141510        TP53
#   ENSMUSG00000041147      Braf    ENSG00000157764        BRAF
