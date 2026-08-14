# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.2 Co-Expression Networks > Weighted Gene Co-Expression Network Analysis (WGCNA)
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Define clinical traits (e.g., disease status, drug response)
datTraits <- read.csv("sample_traits.csv", row.names = 1)

# Calculate module-trait correlations
moduleTraitCor <- cor(mergedMEs, datTraits, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

# Visualize
library(pheatmap)
pheatmap(moduleTraitCor, 
         display_numbers = matrix(ifelse(moduleTraitPvalue < 0.05, "*", ""), nrow(moduleTraitCor)),
         cluster_rows = FALSE, 
         cluster_cols = FALSE)
