# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.2 Docker Containers for Computational Environments > Docker Compose for Multi-Container Setup
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Start all containers
docker-compose up -d

# Output:
# Creating network_analysis ... done
# Creating jupyter_notebook ... done
# Creating rstudio_server ... done

# Access Jupyter: http://localhost:8888
# Access RStudio: http://localhost:8787 (user: rstudio, password: rstudio123)

# Check running containers
docker-compose ps

# View logs
docker-compose logs -f analysis

# Stop everything
docker-compose down
