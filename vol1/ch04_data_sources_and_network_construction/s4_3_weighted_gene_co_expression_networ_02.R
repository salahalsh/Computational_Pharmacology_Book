# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.2 Co-Expression Networks > Weighted Gene Co-Expression Network Analysis (WGCNA)
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Analyze network topology for various soft-thresholding powers
powers <- c(1:20)
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

# Plot scale-free topology fit index vs. power
plot(sft$fitIndices[,1], sft$fitIndices[,2],
     xlab = "Soft Threshold (power)", 
     ylab = "Scale Free Topology Model Fit, signed R²",
     type = "n")
text(sft$fitIndices[,1], sft$fitIndices[,2], labels = powers, cex = 0.9, col = "red")
abline(h = 0.85, col = "red")  # Target: R² > 0.85

# Typical choice: First power where R² > 0.85 and mean connectivity plateaus
# Empirical fallback (WGCNA FAQ): 6-12 for unsigned or signed hybrid, 12-18 for signed
beta <- 8  # Example choice
