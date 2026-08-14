# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.2 Co-Expression Networks > Weighted Gene Co-Expression Network Analysis (WGCNA)
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Calculate intramodular connectivity (kME)
# kME = correlation between gene and module eigengene
kME <- signedKME(datExpr, mergedMEs)

# For module of interest (e.g., "blue" module associated with trait)
module <- "blue"
moduleGenes <- (mergedColors == module)

# Rank genes by kME (module membership)
kME_module <- kME[moduleGenes, paste0("kME", module)]
hubGenes <- names(sort(kME_module, decreasing = TRUE)[1:10])  # Top 10 hubs
