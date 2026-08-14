# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.1 Quality Control Principles > Sample Outlier Detection
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# PCA-based outlier detection
pca <- prcomp(t(log2(counts + 1)), scale. = TRUE)
scores <- pca$x[, 1:2]

# Calculate Mahalanobis distance
maha_dist <- mahalanobis(scores, colMeans(scores), cov(scores))
outliers <- which(maha_dist > qchisq(0.99, df = 2))  # 99th percentile

# Hierarchical clustering
dist_matrix <- dist(t(log2(counts + 1)))
hc <- hclust(dist_matrix, method = "average")
plot(hc, main = "Sample Clustering")
# Identify samples clustering far from their biological group
