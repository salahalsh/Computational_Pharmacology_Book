# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.4 Cross-Study Integration and Meta-Analysis > Meta-Analysis Approaches
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Assume: Each study ranks genes by p-value or fold change
# study1_ranks, study2_ranks, study3_ranks (data frames: gene, rank)

library(RobustRankAggreg)

# Combine rankings
all_rankings <- list(
  study1_ranks$gene,
  study2_ranks$gene,
  study3_ranks$gene
)

# Aggregate ranks
aggregated <- aggregateRanks(all_rankings, method = "RRA")

# Top genes by aggregated rank
top_genes <- aggregated$Name[1:100]
