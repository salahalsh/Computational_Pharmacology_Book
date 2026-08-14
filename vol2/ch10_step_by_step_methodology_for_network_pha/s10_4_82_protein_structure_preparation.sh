# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.2 Protein Structure Preparation
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Using MGLTools' prepare_receptor4.py script

# Method 1: Command line
prepare_receptor4.py -r protein_clean.pdb -o protein_prepared.pdbqt

# Method 2: Using Python wrapper
python << EOF
import os
os.system('prepare_receptor4.py -r protein_clean.pdb -o protein_prepared.pdbqt')
EOF

# What this does:
# 1. Adds polar hydrogens
# 2. Assigns Gasteiger charges
# 3. Merges non-polar hydrogens
# 4. Saves as PDBQT format (required for Vina)
