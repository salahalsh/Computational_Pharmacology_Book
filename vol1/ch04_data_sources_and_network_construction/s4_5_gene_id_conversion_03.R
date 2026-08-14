# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.3 Annotation Mapping and ID Conversion > Gene ID Conversion
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(AnnotationDbi)

# Systematic conversion
# Assume: expr_matrix with Ensembl IDs as rownames
ensembl_ids <- rownames(expr_matrix)

# Convert to symbols
symbols <- mapIds(org.Hs.eg.db, keys = ensembl_ids, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")

# Handle NAs (unmapped IDs)
valid_idx <- !is.na(symbols)
expr_matrix_mapped <- expr_matrix[valid_idx, ]
rownames(expr_matrix_mapped) <- symbols[valid_idx]

# Collapse duplicates (multiple Ensembl → same Symbol)
expr_collapsed <- aggregate(expr_matrix_mapped, by = list(rownames(expr_matrix_mapped)), FUN = mean)
rownames(expr_collapsed) <- expr_collapsed$Group.1
expr_collapsed <- expr_collapsed[, -1]
