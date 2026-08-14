# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.4 Cross-Study Integration and Meta-Analysis > Meta-Analysis Approaches
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Assume: study1_counts, study2_counts, study3_counts (all RNA-seq)
# Same species, similar tissues

# Combine count matrices
all_counts <- cbind(study1_counts, study2_counts, study3_counts)

# Metadata with study labels
all_metadata <- rbind(
  data.frame(sample = colnames(study1_counts), study = "Study1", condition = study1_condition),
  data.frame(sample = colnames(study2_counts), study = "Study2", condition = study2_condition),
  data.frame(sample = colnames(study3_counts), study = "Study3", condition = study3_condition)
)

# Differential expression accounting for study as batch
library(DESeq2)
dds <- DESeqDataSetFromMatrix(all_counts, colData = all_metadata, design = ~ study + condition)
dds <- DESeq(dds)
results <- results(dds, contrast = c("condition", "treated", "control"))

# Study effect absorbed by "study" term in design
