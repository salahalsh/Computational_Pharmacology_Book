# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.3 Step-by-Step MD Protocol
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Start with docked complex
# Extract best pose from Vina output

# Split PDBQT into separate models (if multiple poses)
vina_split --input metformin_docked.pdbqt

# This creates:
# metformin_docked_ligand_1.pdbqt (best pose)
# metformin_docked_ligand_2.pdbqt
# etc.

# Convert best pose to PDB
obabel metformin_docked_ligand_1.pdbqt -O ligand_pose1.pdb

# Combine protein + ligand
cat protein_clean.pdb ligand_pose1.pdb > complex.pdb

# Or use Python:
