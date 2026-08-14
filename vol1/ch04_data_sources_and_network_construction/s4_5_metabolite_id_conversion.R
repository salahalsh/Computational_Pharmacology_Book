# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Metabolite ID Conversion
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Metabolite mapping using multiple databases
# HMDB ID to KEGG ID (example mapping table)
hmdb_to_kegg <- data.frame(
  HMDB = c("HMDB0000148", "HMDB0000687", "HMDB0000122"),
  KEGG = c("C00049", "C00025", "C00041"),
  Name = c("L-Aspartate", "L-Glutamate", "L-Alanine")
)

# Map experimental metabolite IDs
experimental_hmdb <- c("HMDB0000148", "HMDB0000687")
experimental_kegg <- hmdb_to_kegg$KEGG[match(experimental_hmdb, hmdb_to_kegg$HMDB)]
