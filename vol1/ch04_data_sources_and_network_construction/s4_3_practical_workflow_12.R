# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.3 Bayesian Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Given structure, learn parameters (CPDs)
fitted_bn <- bn.fit(bn_hc, data_disc, method = "mle")  # Maximum Likelihood Estimation

# Or Bayesian estimation
fitted_bn <- bn.fit(bn_hc, data_disc, method = "bayes")
