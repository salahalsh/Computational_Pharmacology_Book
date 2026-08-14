# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.7 Trajectory Analysis
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Run MM-PBSA
gmx_MMPBSA -O -i mmpbsa.in -cs md.tpr -ct md.xtc -cg 1 13 -cp topol.top

# Parameters:
# -cs: structure
# -ct: trajectory
# -cg: groups (1=protein, 13=ligand, from make_ndx)
# -cp: topology

# Output: FINAL_RESULTS_MMPBSA.dat
# ΔG_binding (kcal/mol)
