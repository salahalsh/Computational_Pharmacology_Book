# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 1: Environment Setup (15 minutes) > Step 1.1: Install Required Packages
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Create a new conda environment (recommended for beginners)
conda create -n spatial_tutorial python=3.11 -y
conda activate spatial_tutorial

# Install core packages
pip install scanpy==1.10.4
pip install squidpy==1.6.1
pip install numpy==1.26.4
pip install pandas==2.2.3
pip install matplotlib==3.9.3
pip install seaborn==0.13.2
pip install scipy==1.14.1
pip install scikit-learn==1.5.2
pip install scikit-misc==0.5.1  # Required for highly_variable_genes(flavor='seurat_v3')

# Optional: Install for advanced features
pip install harmonypy==0.0.10  # Batch correction
pip install leidenalg==0.10.2   # Clustering algorithm

# Verify installation
python -c "import scanpy as sc; import squidpy as sq; print('✓ Installation successful!')"
