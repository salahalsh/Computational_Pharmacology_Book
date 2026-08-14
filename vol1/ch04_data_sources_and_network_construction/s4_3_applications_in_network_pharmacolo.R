# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.2 Co-Expression Networks > Applications in Network Pharmacology
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Find modules associated with drug response
# datTraits includes column "drug_response" (continuous variable)
# Identify module most correlated with drug_response
best_module <- names(which.max(abs(moduleTraitCor[, "drug_response"])))

# Extract genes in this module
responseGenes <- names(datExpr)[mergedColors == gsub("ME", "", best_module)]

# Identify hub genes
kME_response <- kME[responseGenes, best_module]
hubGenes <- names(sort(kME_response, decreasing = TRUE)[1:20])

# These hub genes are candidate biomarkers/targets for drug response
