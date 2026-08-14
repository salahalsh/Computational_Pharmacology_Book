# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.2 Docker Containers for Computational Environments > Creating a Dockerfile for Network Pharmacology
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Dockerfile for Berberine Network Pharmacology Analysis
# Author: Salah Alshehade
# Date: 2024-02-13

# Start from official Python image
FROM python:3.11-slim

# Metadata
LABEL maintainer="salah_alsh@outlook.com"
LABEL description="Network pharmacology analysis environment"
LABEL version="1.0"

# Install system dependencies
RUN apt-get update && apt-get install -y \
    build-essential \
    curl \
    git \
    graphviz \
    libxml2-dev \
    libcurl4-openssl-dev \
    && rm -rf /var/lib/apt/lists/*

# Set working directory
WORKDIR /analysis

# Copy requirements file
COPY requirements.txt .

# Install Python packages
RUN pip install --no-cache-dir -r requirements.txt

# Copy analysis scripts
COPY scripts/ ./scripts/
COPY data/ ./data/

# Set environment variables
ENV PYTHONUNBUFFERED=1
ENV MPLBACKEND=Agg

# Default command
CMD ["python", "--version"]

# Usage instructions
# Build: docker build -t berberine-analysis:1.0 .
# Run: docker run -it berberine-analysis:1.0
