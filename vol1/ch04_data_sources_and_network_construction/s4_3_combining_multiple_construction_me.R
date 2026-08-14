# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.5 Integration and Best Practices > Combining Multiple Construction Methods
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Consensus network: edges supported by ≥ 2 methods
methods <- list(
  correlation = cor_network,
  wgcna = wgcna_network,
  string = string_network
)

# Find common edges
edge_votes <- table(c(as_edgelist(correlation), 
                      as_edgelist(wgcna_network), 
                      as_edgelist(string_network)))

# Keep edges with ≥ 2 votes
consensus_edges <- names(edge_votes[edge_votes >= 2])
