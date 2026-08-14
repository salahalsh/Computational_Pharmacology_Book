# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.2 Docker Containers for Computational Environments > Sharing Docker Images > Option 2: Save as File
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Save image to tar file
docker save berberine-analysis:1.0 | gzip > berberine-analysis-v1.0.tar.gz

# Share file (Zenodo, FigShare, etc.)
# Others can load:
docker load < berberine-analysis-v1.0.tar.gz
