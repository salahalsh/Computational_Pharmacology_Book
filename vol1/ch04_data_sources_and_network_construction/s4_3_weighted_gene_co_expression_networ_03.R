# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.2 Co-Expression Networks > Weighted Gene Co-Expression Network Analysis (WGCNA)
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Signed network: positive correlations become positive adjacency
adjacency <- adjacency(datExpr, power = beta, type = "signed")
