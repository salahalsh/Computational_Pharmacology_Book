# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.4 Knowledge-Driven Network Assembly > Workflow: Database-Driven PPI Network
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(KEGGREST)

# Retrieve pathways for genes
pathways <- list()
for (gene in genes) {
  pathway_info <- keggFind("pathway", gene)
  pathways[[gene]] <- pathway_info
}

# Get genes in a specific pathway (e.g., "hsa04110" = Cell Cycle)
pathway_genes <- keggGet("hsa04110")[[1]]$GENE
pathway_gene_ids <- pathway_genes[seq(1, length(pathway_genes), 2)]  # Extract gene IDs

# Retrieve interactions among pathway genes from STRING
pathway_network_ids <- string_db$map(data.frame(gene = pathway_gene_ids), "gene")
pathway_interactions <- string_db$get_interactions(pathway_network_ids$STRING_id)

# Network
pathway_network <- graph_from_data_frame(pathway_interactions[, c("from", "to")], directed = FALSE)
