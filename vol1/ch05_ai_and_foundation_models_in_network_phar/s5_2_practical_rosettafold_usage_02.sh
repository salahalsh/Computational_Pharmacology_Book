# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.3 RoseTTAFold: University of Washington's Approach > Practical RoseTTAFold Usage
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Predict structure
./run_pyrosetta_ver.sh input.fa output_dir

# Input: input.fa (FASTA file with sequence)
# Output: output_dir/model.pdb (predicted structure)
