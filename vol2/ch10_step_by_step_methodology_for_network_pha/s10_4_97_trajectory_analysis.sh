# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.7 Trajectory Analysis
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Calculate RMSD (protein backbone)
gmx rms -s md.tpr -f md.xtc -o rmsd_protein.xvg -tu ns

# Select groups:
# 1. Backbone (for least-squares fit)
# 2. Backbone (for RMSD calculation)

# Calculate RMSD (ligand)
gmx rms -s md.tpr -f md.xtc -o rmsd_ligand.xvg -tu ns

# Select:
# 1. Protein (for fit)
# 2. Ligand (for RMSD)
