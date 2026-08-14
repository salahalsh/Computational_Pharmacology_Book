# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.5 Integration of Heterogeneous Data Sources > 4.5.5 Metadata Standardization and FAIR Principles > Metadata Standards
# Source file: section_4_5_heterogeneous_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Standardized metadata data frame
metadata <- data.frame(
  sample_id = c("S1", "S2", "S3"),
  organism = c("Homo sapiens", "Homo sapiens", "Homo sapiens"),
  tissue = c("Liver", "Liver", "Liver"),
  disease = c("NAFLD", "NAFLD", "Healthy"),
  age = c(45, 52, 48),
  sex = c("Male", "Female", "Male"),
  treatment = c("Drug_A", "Drug_A", "Vehicle"),
  timepoint = c("24h", "24h", "24h"),
  batch = c(1, 1, 2),
  sequencing_platform = c("Illumina_NovaSeq", "Illumina_NovaSeq", "Illumina_NovaSeq"),
  library_prep = c("TruSeq", "TruSeq", "TruSeq"),
  read_length = c(150, 150, 150),
  stringsAsFactors = FALSE
)

# Save with data
write.csv(metadata, "metadata.csv", row.names = FALSE)
