# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.1 Version Control for Analysis Scripts > Best Practices for Commit Messages
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

git commit -m "feat: Add multi-target docking workflow

Implements AutoDock Vina pipeline for screening compounds
against 5 Alzheimer's targets (AChE, BChE, MAO-B, NMDAR, GSK3β).

Includes:
- Protein preparation (PDB download, cleanup)
- Ligand preparation (SMILES to 3D)
- Docking parameter optimization
- Results parsing and ranking

Closes #23"
