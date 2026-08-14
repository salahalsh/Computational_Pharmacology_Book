# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Metabolite ID Conversion
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Using metaboliteIDmapping (if available)
library(metaboliteIDmapping)

# Convert between ID systems
# Note: This is an example; actual package/function may vary
hmdb_ids <- c("HMDB0000148", "HMDB0000687")
kegg_ids <- convertID(hmdb_ids, from = "HMDB", to = "KEGG")
