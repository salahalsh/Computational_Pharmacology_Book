# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.4 Knowledge-Driven Network Assembly > Workflow: Database-Driven PPI Network
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(STRINGdb)

# Initialize STRING database (species = 9606 for human)
string_db <- STRINGdb$new(version = "12.0", species = 9606, score_threshold = 700)

# Define genes of interest (e.g., differentially expressed genes)
genes <- c("TP53", "BRCA1", "EGFR", "MYC", "KRAS")  # Example

# Map to STRING IDs
genes_mapped <- string_db$map(data.frame(gene = genes), "gene", removeUnmappedRows = TRUE)

# Get interactions
interactions <- string_db$get_interactions(genes_mapped$STRING_id)

# Convert to network
library(igraph)
network <- graph_from_data_frame(interactions[, c("from", "to", "combined_score")], directed = FALSE)
