# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.2 Docker Containers for Computational Environments > Sharing Docker Images > Option 1: Docker Hub (Public)
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Login to Docker Hub
docker login
# Username: yourusername
# Password: [your token]

# Tag image
docker tag berberine-analysis:1.0 yourusername/berberine-analysis:1.0

# Push to Docker Hub
docker push yourusername/berberine-analysis:1.0

# Others can now pull and use:
docker pull yourusername/berberine-analysis:1.0
