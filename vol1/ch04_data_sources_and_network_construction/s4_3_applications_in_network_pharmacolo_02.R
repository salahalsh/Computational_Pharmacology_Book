# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.3 Bayesian Networks > Applications in Network Pharmacology
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Data: Drug treatment (dose), gene expression (multiple genes), phenotype (response)
# Goal: Infer drug → gene → response pathway

# Enforce knowledge: Drug can only affect genes (not vice versa)
blacklist <- data.frame(from = colnames(data_disc)[grepl("Gene", colnames(data_disc))],
                         to = "Drug")

# Learn structure with constraints
bn_moa <- hc(data_disc, blacklist = blacklist)

# Identify genes directly downstream of drug
drug_targets <- children(bn_moa, "Drug")

# Identify genes affecting phenotype
phenotype_regulators <- parents(bn_moa, "Phenotype")

# MOA: Drug → drug_targets → intermediate genes → phenotype_regulators → Phenotype
