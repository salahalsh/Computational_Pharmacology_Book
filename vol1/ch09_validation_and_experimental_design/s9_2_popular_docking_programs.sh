# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.2 Molecular Docking and Binding Affinity Prediction > 9.2.2 Docking Software and Protocols > Popular Docking Programs
# Source file: section_9_2_molecular_docking.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

vina --receptor protein.pdbqt --ligand ligand.pdbqt \
     --center_x 25.0 --center_y 30.0 --center_z 35.0 \
     --size_x 20 --size_y 20 --size_z 20 \
     --out output.pdbqt --log log.txt
