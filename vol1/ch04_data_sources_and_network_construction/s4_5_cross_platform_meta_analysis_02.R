# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.4 Cross-Study Integration and Meta-Analysis > Cross-Platform Meta-Analysis
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Vote counting: How many studies show gene as up-regulated?
gene_votes <- data.frame(
  gene = common_genes,
  study1_up = study1_fc[common_genes] > 1,
  study2_up = study2_fc[common_genes] > 1,
  study3_up = study3_fc[common_genes] > 1
)

gene_votes$total_up <- rowSums(gene_votes[, c("study1_up", "study2_up", "study3_up")])

# Genes up-regulated in ≥ 2/3 studies
consistent_up <- gene_votes$gene[gene_votes$total_up >= 2]
