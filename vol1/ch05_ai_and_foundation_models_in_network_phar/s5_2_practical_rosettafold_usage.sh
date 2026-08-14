# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.3 RoseTTAFold: University of Washington's Approach > Practical RoseTTAFold Usage
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Clone repository
git clone https://github.com/RosettaCommons/RoseTTAFold
cd RoseTTAFold

# Install dependencies
conda env create -f RoseTTAFold-linux.yml
conda activate RoseTTAFold

# Download model weights
./install_dependencies.sh
