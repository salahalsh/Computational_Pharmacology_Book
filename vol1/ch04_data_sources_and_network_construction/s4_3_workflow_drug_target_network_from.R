# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.4 Knowledge-Driven Network Assembly > Workflow: Drug-Target Network from DrugBank
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Assuming DrugBank XML or CSV downloaded and parsed
# For demonstration, hypothetical data frame:
drugbank_data <- read.csv("drugbank_targets.csv")  # Columns: drug_id, drug_name, target_gene

# Filter for approved drugs
approved <- subset(drugbank_data, status == "approved")

# Create bipartite network (drugs and targets as nodes)
edges <- approved[, c("drug_name", "target_gene")]
drug_target_net <- graph_from_data_frame(edges, directed = TRUE)

# Mark node types
V(drug_target_net)$type <- ifelse(V(drug_target_net)$name %in% approved$drug_name, "drug", "target")

# Expand targets to PPIs (integrate with STRING)
targets <- unique(approved$target_gene)
target_interactions <- string_db$get_interactions(string_db$map(data.frame(gene = targets), "gene")$STRING_id)

# Combine drug-target network with target-target PPI network
target_net <- graph_from_data_frame(target_interactions[, c("from", "to")], directed = FALSE)
combined_network <- igraph::union(drug_target_net, target_net)
