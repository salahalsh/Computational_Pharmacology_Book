# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Best Practices for ID Conversion
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Complete annotation workflow
convert_and_integrate <- function(dataset1_ensembl, dataset2_symbol) {
  # Step 1: Convert dataset1 Ensembl IDs to Symbols
  symbols1 <- mapIds(org.Hs.eg.db, keys = rownames(dataset1_ensembl), 
                      column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  valid1 <- !is.na(symbols1)
  dataset1_mapped <- dataset1_ensembl[valid1, ]
  rownames(dataset1_mapped) <- symbols1[valid1]
  
  # Step 2: Handle duplicates (average expression)
  dataset1_collapsed <- aggregate(dataset1_mapped, by = list(rownames(dataset1_mapped)), FUN = mean)
  rownames(dataset1_collapsed) <- dataset1_collapsed$Group.1
  dataset1_collapsed <- dataset1_collapsed[, -1]
  
  # Step 3: Find common genes
  common_genes <- intersect(rownames(dataset1_collapsed), rownames(dataset2_symbol))
  cat("Common genes:", length(common_genes), "\n")
  cat("Dataset1 mapped:", nrow(dataset1_collapsed), "Dataset2:", nrow(dataset2_symbol), "\n")
  
  # Step 4: Subset to common genes
  integrated <- cbind(dataset1_collapsed[common_genes, ], dataset2_symbol[common_genes, ])
  
  return(integrated)
}
