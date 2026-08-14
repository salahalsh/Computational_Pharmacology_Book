# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.6 Quality Control for Integrated Datasets > Post-Integration QC
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# If studies measure same comparison, DE results should be consistent

# Study 1 DE
de_study1 <- perform_DE(dataset1, condition1)

# Study 2 DE
de_study2 <- perform_DE(dataset2, condition2)

# Concordance: correlation of log2FC
common_genes <- intersect(rownames(de_study1), rownames(de_study2))
cor_logFC <- cor(de_study1[common_genes, "log2FoldChange"], 
                  de_study2[common_genes, "log2FoldChange"])

cat("Log2FC correlation between studies:", cor_logFC, "\n")
# High correlation (> 0.6): good concordance
# Low correlation (< 0.3): studies measuring different biology or poor integration
