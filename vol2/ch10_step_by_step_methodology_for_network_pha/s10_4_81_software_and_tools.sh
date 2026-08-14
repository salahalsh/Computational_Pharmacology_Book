# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.1 Software and Tools
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# AutoDock Vina
sudo apt-get update
sudo apt-get install autodock-vina

# Verify installation
vina --version
# Output: AutoDock Vina 1.1.2

# Open Babel
sudo apt-get install openbabel

# Verify
obabel -V
# Output: Open Babel 3.1.0

# PyMOL (optional, for visualization)
sudo apt-get install pymol

# MGLTools (download from website)
# http://mgltools.scripps.edu/downloads
# Install manually
