# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Gene ID Conversion
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(org.Hs.eg.db)

# Symbol to Entrez
symbols <- c("TP53", "BRCA1", "EGFR")
entrez_ids <- mapIds(org.Hs.eg.db, keys = symbols, column = "ENTREZID", keytype = "SYMBOL")

# Entrez to Ensembl
ensembl_ids <- mapIds(org.Hs.eg.db, keys = entrez_ids, column = "ENSEMBL", keytype = "ENTREZID")

# Multiple mappings (1:many)
all_mappings <- select(org.Hs.eg.db, keys = symbols, columns = c("ENTREZID", "ENSEMBL"), keytype = "SYMBOL")
