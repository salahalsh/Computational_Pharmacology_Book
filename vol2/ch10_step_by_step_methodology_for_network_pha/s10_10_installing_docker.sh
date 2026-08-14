# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.2 Docker Containers for Computational Environments > Installing Docker
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Ubuntu/Debian
curl -fsSL https://get.docker.com -o get-docker.sh
sudo sh get-docker.sh
sudo usermod -aG docker $USER  # Run docker without sudo
# Log out and back in

# macOS/Windows
# Download Docker Desktop from https://www.docker.com/products/docker-desktop

# Verify installation
docker --version
# Output: Docker version 24.0.7, build afdd53b

# Test with hello-world
docker run hello-world
