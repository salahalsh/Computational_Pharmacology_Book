# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.4 Knowledge-Driven Network Assembly > Hybrid Approach: Knowledge-Guided Data-Driven Networks
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Step 1: Get PPI network from STRING
ppi_network <- string_db$get_interactions(all_genes)

# Step 2: Load expression data
expr <- read.csv("expression.csv", row.names = 1)

# Map STRING IDs to gene symbols
ppi_network$from_gene <- string_db$get_aliases(ppi_network$from)[,2]
ppi_network$to_gene <- string_db$get_aliases(ppi_network$to)[,2]

# Step 3: Filter by expression (keep edges only if both genes expressed)
expressed_genes <- colnames(expr)
ppi_filtered <- subset(ppi_network, from_gene %in% expressed_genes & to_gene %in% expressed_genes)

# Step 4: Weight by correlation
cor_matrix <- cor(expr)
for (i in 1:nrow(ppi_filtered)) {
  gene1 <- ppi_filtered$from_gene[i]
  gene2 <- ppi_filtered$to_gene[i]
  ppi_filtered$weight[i] <- abs(cor_matrix[gene1, gene2])
}

# Step 5: Add high-correlation edges not in database
threshold <- 0.9
high_cor_pairs <- which(abs(cor_matrix) > threshold, arr.ind = TRUE)
novel_edges <- data.frame(from_gene = rownames(cor_matrix)[high_cor_pairs[,1]],
                           to_gene = colnames(cor_matrix)[high_cor_pairs[,2]],
                           weight = cor_matrix[high_cor_pairs],
                           source = "correlation")
novel_edges <- subset(novel_edges, from_gene != to_gene)  # Remove self-loops

# Combine
ppi_filtered$source <- "STRING"
combined_edges <- rbind(ppi_filtered[, c("from_gene", "to_gene", "weight", "source")],
                         novel_edges)

# Network
hybrid_network <- graph_from_data_frame(combined_edges[, c("from_gene", "to_gene", "weight")], 
                                         directed = FALSE)
E(hybrid_network)$source <- combined_edges$source
