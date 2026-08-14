# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.3 Batch Effect Detection and Correction > Batch Effect Detection
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(ggplot2)
library(FactoMineR)

# PCA colored by batch
pca <- PCA(t(log2(counts + 1)), graph = FALSE)
pca_df <- data.frame(PC1 = pca$ind$coord[,1], 
                      PC2 = pca$ind$coord[,2],
                      batch = metadata$batch,
                      condition = metadata$condition)

ggplot(pca_df, aes(x = PC1, y = PC2, color = batch, shape = condition)) +
  geom_point(size = 3) +
  theme_bw()
# If samples cluster by batch rather than condition → batch effect
