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

# Canonical key for an undirected edge: endpoints sorted, so A-B and B-A match
edge_keys <- function(g) {
  el <- as_edgelist(g)
  apply(el, 1, function(e) paste(sort(e), collapse = "|"))
}

# Count how many methods recovered each edge.
# Note: tabulating as_edgelist() directly would count VERTEX names, not edges,
# because as_edgelist() returns a two-column matrix that c() flattens.
edge_votes <- table(unlist(lapply(methods, edge_keys)))

# Keep edges with ≥ 2 votes
consensus_keys <- names(edge_votes[edge_votes >= 2])
consensus_edges <- do.call(rbind, strsplit(consensus_keys, "|", fixed = TRUE))
