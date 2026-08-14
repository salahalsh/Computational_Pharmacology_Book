# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.3 Bayesian Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# PC algorithm with α = 0.05 significance level
bn_pc <- pc.stable(data_disc, alpha = 0.05)

# Plot
graphviz.plot(bn_pc)
