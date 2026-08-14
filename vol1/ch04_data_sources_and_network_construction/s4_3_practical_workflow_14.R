# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.3 Bayesian Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Bootstrap to assess edge confidence
boot_result <- boot.strength(data_disc, R = 200, algorithm = "hc")

# Filter edges by strength (e.g., > 0.5 = present in >50% of bootstrap samples)
averaged_net <- averaged.network(boot_result, threshold = 0.5)
graphviz.plot(averaged_net)
