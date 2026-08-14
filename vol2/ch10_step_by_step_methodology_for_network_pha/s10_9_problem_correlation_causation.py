# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.2 Over-Interpretation of Correlations > Problem: Correlation ≠ Causation
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# WRONG interpretation
"""
Gene A and Gene B show r=0.85 correlation (p<0.001) in our network.
Therefore, Gene A regulates Gene B.
"""

# This ignores:
# 1. Correlation could be due to confounding variable C
# 2. Both could be downstream of common regulator
# 3. Correlation could be spurious (multiple testing)
# 4. Direction of causality unknown
