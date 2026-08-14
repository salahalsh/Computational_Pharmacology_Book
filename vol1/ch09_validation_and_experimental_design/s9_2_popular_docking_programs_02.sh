# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.2 Molecular Docking and Binding Affinity Prediction > 9.2.2 Docking Software and Protocols > Popular Docking Programs
# Source file: section_9_2_molecular_docking.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

gnina --receptor protein.pdb --ligand ligand.sdf \
      --center_x 25 --center_y 30 --center_z 35 \
      --size_x 20 --size_y 20 --size_z 20 \
      --out output.sdf --log log.txt \
      --cnn_scoring --cnn_model default2018
