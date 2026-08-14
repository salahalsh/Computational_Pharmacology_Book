# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.1 Network Construction Errors > Problem 1: Database Version Mismatches
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# January 2024 analysis
from pypath.inputs import string

# STRING v11.5
interactions_v11 = string.string_interactions(ncbi_tax_id=9606, version='11.5')
print(f"Interactions (v11.5): {len(interactions_v11)}")
# Output: 5,214,234 interactions

# June 2024 - database updated
interactions_v12 = string.string_interactions(ncbi_tax_id=9606, version='12.0')
print(f"Interactions (v12.0): {len(interactions_v12)}")
# Output: 5,689,127 interactions (+9% increase!)

# Problem: Network topology changed!
