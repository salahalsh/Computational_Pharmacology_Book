# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.1 Version Control for Analysis Scripts > Setting Up Git for Network Pharmacology
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Create project directory
mkdir berberine_network_pharmacology
cd berberine_network_pharmacology

# Initialize Git repository
git init
# Output: Initialized empty Git repository in .../berberine_network_pharmacology/.git/

# Create directory structure
mkdir -p {data/raw,data/processed,scripts,results,figures,docs}

# Create README
cat > README.md << 'EOF'
# Berberine Network Pharmacology Study

## Project Overview
Multi-target network analysis of berberine in type 2 diabetes.

## Authors
- Dr. Salah Alshehade (MAHSA University)

## Structure
- `data/raw/`: Original data files (never modified)
- `data/processed/`: Cleaned/processed data
- `scripts/`: Analysis code
- `results/`: Analysis outputs
- `figures/`: Publication-quality figures
- `docs/`: Documentation and protocols

## Requirements
See `environment.yml` for computational environment.

## Citation
If you use this code, please cite: [Paper DOI]
EOF

# Create .gitignore
cat > .gitignore << 'EOF'
# Python
__pycache__/
*.py[cod]
.ipynb_checkpoints/
*.egg-info/

# R
.Rhistory
.RData
.Rproj.user/

# Data (large files)
data/raw/*.csv
data/raw/*.h5
*.zip
*.tar.gz

# Results (can be regenerated)
results/temp/
*.tmp

# OS files
.DS_Store
Thumbs.db

# Sensitive
credentials.txt
*.key
EOF

# First commit
git add README.md .gitignore
git commit -m "Initial commit: Project structure"
