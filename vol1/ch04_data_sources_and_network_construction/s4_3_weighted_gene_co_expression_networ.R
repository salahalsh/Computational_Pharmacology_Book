# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.2 Co-Expression Networks > Weighted Gene Co-Expression Network Analysis (WGCNA)
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(WGCNA)

# Load expression data (rows = samples, columns = genes)
datExpr <- read.csv("expression_data.csv", row.names = 1)

# Filter genes: remove low variance, low expression
# Keep genes with variance > 25th percentile
geneVariance <- apply(datExpr, 2, var)
datExpr <- datExpr[, geneVariance > quantile(geneVariance, 0.25)]

# Check for outlier samples
sampleTree <- hclust(dist(datExpr), method = "average")
plot(sampleTree)  # Visually identify outliers
# Remove outliers if identified
