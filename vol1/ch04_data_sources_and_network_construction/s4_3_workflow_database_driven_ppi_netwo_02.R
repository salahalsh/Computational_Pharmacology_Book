# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.4 Knowledge-Driven Network Assembly > Workflow: Database-Driven PPI Network
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Get first neighbors (interactors) of seed genes
neighbors <- string_db$get_neighbors(genes_mapped$STRING_id)

# Retrieve interactions among all genes (seeds + neighbors)
all_genes <- unique(c(genes_mapped$STRING_id, unlist(neighbors)))
expanded_interactions <- string_db$get_interactions(all_genes)

# Network
expanded_network <- graph_from_data_frame(expanded_interactions[, c("from", "to", "combined_score")], 
                                           directed = FALSE)
