# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.2 Co-Expression Networks > Weighted Gene Co-Expression Network Analysis (WGCNA)
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Export top edges for Cytoscape
# Select module of interest
moduleGenes <- names(datExpr)[mergedColors == "blue"]
inModule <- is.finite(match(dimnames(TOM)[[1]], moduleGenes))
modTOM <- TOM[inModule, inModule]

# Export top 500 edges
threshold <- quantile(modTOM[upper.tri(modTOM)], 0.99)  # Top 1%
edges <- which(modTOM > threshold, arr.ind = TRUE)
edges_df <- data.frame(
  gene1 = rownames(modTOM)[edges[,1]],
  gene2 = colnames(modTOM)[edges[,2]],
  weight = modTOM[edges]
)
write.csv(edges_df, "module_blue_network.csv", row.names = FALSE)
