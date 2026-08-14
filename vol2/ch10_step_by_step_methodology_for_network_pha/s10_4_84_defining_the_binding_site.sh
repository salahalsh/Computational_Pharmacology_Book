# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.4 Defining the Binding Site
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Install FPocket
# Linux: sudo apt-get install fpocket
# macOS: brew install fpocket

# Run pocket detection
fpocket -f protein_clean.pdb

# Output: protein_clean_out/
#   - pockets/ (predicted binding sites)
#   - pocket1_atm.pdb (top-ranked pocket)

# Visualize in PyMOL:
# load protein_clean.pdb
# load protein_clean_out/pockets/pocket1_atm.pdb

# Get pocket center manually from PyMOL or use script
