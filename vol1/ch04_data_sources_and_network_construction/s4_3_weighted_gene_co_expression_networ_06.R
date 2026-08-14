# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.2 Co-Expression Networks > Weighted Gene Co-Expression Network Analysis (WGCNA)
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Hierarchical clustering using TOM dissimilarity
geneTree <- hclust(as.dist(dissTOM), method = "average")

# Module identification using dynamic tree cut
minModuleSize <- 30  # Minimum genes per module
dynamicMods <- cutreeDynamic(dendro = geneTree, 
                              distM = dissTOM,
                              deepSplit = 2, 
                              pamRespectsDendro = FALSE,
                              minClusterSize = minModuleSize)

# Assign colors to modules
dynamicColors <- labels2colors(dynamicMods)
table(dynamicColors)  # Count genes per module
