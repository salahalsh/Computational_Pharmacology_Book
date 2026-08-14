# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.3 Step-by-Step MD Protocol
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Define cubic box (1.0 nm from protein edge)
gmx editconf -f processed.gro -o boxed.gro -c -d 1.0 -bt cubic

# Visualize box size
# Box: 8.5 x 8.5 x 8.5 nm³ (example)
