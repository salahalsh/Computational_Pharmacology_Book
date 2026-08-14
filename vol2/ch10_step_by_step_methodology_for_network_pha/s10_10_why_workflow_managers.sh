# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.3 Workflow Management Systems > Why Workflow Managers?
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Manual pipeline (error-prone!)
python 01_download_data.py
python 02_preprocess.py
python 03_build_network.py
python 04_analyze_network.py
python 05_pathway_enrichment.py
python 06_generate_figures.py
