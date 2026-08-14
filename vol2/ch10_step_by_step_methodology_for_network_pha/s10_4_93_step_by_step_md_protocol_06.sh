# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.3 Step-by-Step MD Protocol
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Create TPR file for adding ions
gmx grompp -f ions.mdp -c solvated.gro -p topol.top -o ions.tpr

# ions.mdp contains:
# integrator  = steep
# nsteps      = 0

# Add ions
gmx genion -s ions.tpr -o ionized.gro -p topol.top -pname NA -nname CL -neutral

# Select group: SOL (solvent)
# System is now neutral
