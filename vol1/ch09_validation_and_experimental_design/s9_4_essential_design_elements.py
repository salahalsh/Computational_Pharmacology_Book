# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.4 In Vivo Validation: The Translation Challenge > 9.4.3 Rigorous Experimental Design: Addressing the Reproducibility Crisis > Essential Design Elements
# Source file: section_9_4_in_vivo_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import random

animals = ['Mouse_' + str(i) for i in range(1, 31)]
random.shuffle(animals)

# Assign to groups
control = animals[:10]
low_dose = animals[10:20]
high_dose = animals[20:30]

print("Randomization ensures:")
print("  - Baseline characteristics balanced")
print("  - Confounders equally distributed")
print("  - Unbiased group assignment")
