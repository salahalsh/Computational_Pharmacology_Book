# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.5 Metadata Standardization and FAIR Principles > Ontologies for Controlled Vocabularies
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(ontologyIndex)

# Load Gene Ontology
go <- get_ontology("http://purl.obolibrary.org/obo/go.obo")

# Standardize tissue names
# User input: "hepatocyte"
# Ontology term: "hepatocyte" (CL:0000182)

# Map to ontology ID
tissue_ontology <- data.frame(
  tissue_name = c("Liver", "Heart", "Brain"),
  UBERON_ID = c("UBERON:0002107", "UBERON:0000948", "UBERON:0000955")
)

# Add ontology IDs to metadata
metadata$tissue_ontology <- tissue_ontology$UBERON_ID[match(metadata$tissue, tissue_ontology$tissue_name)]
