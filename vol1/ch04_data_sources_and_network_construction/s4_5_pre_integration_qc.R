# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.6 Quality Control for Integrated Datasets > Pre-Integration QC
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Before integration, QC each dataset separately
for (i in 1:length(dataset_list)) {
  cat("Dataset", i, "\n")
  cat("  Dimensions:", dim(dataset_list[[i]]), "\n")
  cat("  Missing values:", sum(is.na(dataset_list[[i]])) / prod(dim(dataset_list[[i]])) * 100, "%\n")
  cat("  Sample correlation range:", range(cor(dataset_list[[i]], use = "pairwise.complete.obs")), "\n")
}
