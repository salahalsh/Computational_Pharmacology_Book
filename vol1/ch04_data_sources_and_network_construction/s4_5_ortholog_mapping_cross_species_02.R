# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Ortholog Mapping (Cross-Species)
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Some genes have multiple orthologs (1:many or many:many)
# Strategy: Take 1:1 orthologs first, then handle complex cases

# Filter 1:1 orthologs
ortholog_counts <- table(orthologs$ensembl_gene_id)
one_to_one <- names(ortholog_counts[ortholog_counts == 1])

orthologs_filtered <- orthologs[orthologs$ensembl_gene_id %in% one_to_one, ]

# For many:many: take highest-confidence ortholog (requires orthology confidence scores)
# Or: collapse expression by taking mean/max
