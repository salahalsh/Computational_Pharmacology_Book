# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.5 Integration and Best Practices > Computational Considerations
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Parallelize WGCNA
library(WGCNA)
enableWGCNAThreads(nThreads = 8)  # Use 8 cores

# Parallelize correlation
library(parallel)
cl <- makeCluster(8)
cor_matrix <- parCor(datExpr, cluster = cl)
stopCluster(cl)
