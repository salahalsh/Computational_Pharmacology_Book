# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.3 Network Construction Methods > 4.3.3 Bayesian Networks > Practical Workflow
# Source file: section_4_3_network_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(bnlearn)

# Load data (rows = samples, columns = variables)
# Bayesian networks work with discrete or continuous data
# For continuous, either discretize or use Gaussian BN

data <- read.csv("expression_data.csv", row.names = 1)

# Discretize data (if needed)
# Equal-width bins
data_disc <- discretize(data, method = "interval", breaks = 3)

# Equal-frequency bins
data_disc <- discretize(data, method = "quantile", breaks = 3)
