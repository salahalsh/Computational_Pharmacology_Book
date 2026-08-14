# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.3 Bayesian Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# k-fold cross-validation to assess predictive performance
cv_result <- bn.cv(data_disc, bn = "hc", algorithm.args = list(score = "bic"), k = 10)

# Average log-likelihood
mean(cv_result$loss)
