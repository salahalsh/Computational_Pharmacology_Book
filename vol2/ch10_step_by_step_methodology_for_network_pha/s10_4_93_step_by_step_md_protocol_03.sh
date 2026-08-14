# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.3 Step-by-Step MD Protocol
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Install ACPYPE (for ligand parameters)
pip install acpype

# Generate ligand topology
acpype -i ligand_pose1.pdb -n 0

# This creates:
# ligand_pose1.acpype/
#   - ligand_GMX.gro (structure)
#   - ligand_GMX.itp (topology)
#   - ligand_GMX.top

# Merge with protein topology manually
# (add ligand .itp include to topol.top)
