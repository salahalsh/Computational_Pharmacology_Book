# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.3 Bayesian Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Query network: What is P(GeneA | GeneB = high, GeneC = low)?
# Set evidence
evidence <- list(GeneB = "high", GeneC = "low")

# Compute conditional probability
cpquery(fitted_bn, event = (GeneA == "high"), evidence = evidence)
