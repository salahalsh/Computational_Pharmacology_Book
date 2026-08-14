# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.1 Version Control for Analysis Scripts > Setting Up Git for Network Pharmacology
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Set your identity (appears in commits)
git config --global user.name "Salah Alshehade"
git config --global user.email "salah_alsh@outlook.com"

# Set default editor
git config --global core.editor "nano"

# Helpful aliases
git config --global alias.st status
git config --global alias.co checkout
git config --global alias.br branch
git config --global alias.ci commit

# Check configuration
git config --list
