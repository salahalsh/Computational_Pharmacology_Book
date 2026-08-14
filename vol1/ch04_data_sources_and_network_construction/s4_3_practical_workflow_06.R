# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.1 Correlation-Based Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(igraph)

# Create network from adjacency matrix
network <- graph_from_adjacency_matrix(adj_matrix, 
                                        mode = "undirected", 
                                        weighted = NULL)

# Add edge weights (correlation values)
E(network)$weight <- cor_matrix[which(adj_matrix == 1, arr.ind = TRUE)]
