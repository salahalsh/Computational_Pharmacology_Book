# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.1 Version Control for Analysis Scripts > GitHub: Sharing and Collaboration
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Collaborator clones repository
git clone https://github.com/yourusername/berberine-network-pharmacology.git
cd berberine-network-pharmacology

# Collaborator creates feature branch
git checkout -b feature/add-validation-experiments

# Makes changes
# ... edit files ...

# Commits and pushes
git add scripts/validation_analysis.R
git commit -m "Add in vitro validation analysis"
git push origin feature/add-validation-experiments

# On GitHub: Creates Pull Request
# You review, discuss, merge
