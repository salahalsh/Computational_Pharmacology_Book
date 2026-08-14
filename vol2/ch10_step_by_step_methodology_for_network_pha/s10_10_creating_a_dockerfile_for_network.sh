# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.2 Docker Containers for Computational Environments > Creating a Dockerfile for Network Pharmacology
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Build Docker image
docker build -t berberine-analysis:1.0 .

# Output:
# [+] Building 234.5s (12/12) FINISHED
# => [1/6] FROM python:3.11-slim
# => [2/6] RUN apt-get update && apt-get install...
# => [3/6] WORKDIR /analysis
# => [4/6] COPY requirements.txt .
# => [5/6] RUN pip install --no-cache-dir...
# => [6/6] COPY scripts/ ./scripts/
# Successfully built a1b2c3d4e5f6
# Successfully tagged berberine-analysis:1.0

# Run container interactively
docker run -it berberine-analysis:1.0 /bin/bash

# Inside container:
root@abc123:/analysis# python scripts/network_construction.py
# Analysis runs in exact same environment every time!

# Run specific script
docker run berberine-analysis:1.0 python scripts/network_construction.py

# Run with volume mount (access local data)
docker run -v $(pwd)/data:/analysis/data \
           -v $(pwd)/results:/analysis/results \
           berberine-analysis:1.0 \
           python scripts/network_construction.py
