# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Protein ID Conversion
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(UniProt.ws)

# UniProt accessions to gene symbols
up <- UniProt.ws(taxId = 9606)  # Human
uniprot_ids <- c("P04637", "P38398", "P01106")

# Query UniProt
proteins <- select(up, keys = uniprot_ids, columns = c("UNIPROTKB", "GENENAME", "PROTEIN-NAMES"), keytype = "UNIPROTKB")

# Alternative: use org.Hs.eg.db
gene_symbols <- mapIds(org.Hs.eg.db, keys = uniprot_ids, column = "SYMBOL", keytype = "UNIPROT")
