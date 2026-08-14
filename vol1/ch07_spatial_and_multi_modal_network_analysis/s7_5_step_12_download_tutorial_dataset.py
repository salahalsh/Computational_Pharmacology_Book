# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 1: Environment Setup (15 minutes) > Step 1.2: Download Tutorial Dataset
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc
import squidpy as sq
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import warnings
warnings.filterwarnings('ignore')

# Set plotting parameters for nice visualizations
sc.set_figure_params(dpi=100, fontsize=10, figsize=(6, 6))
sns.set_style('white')

print("✓ All packages imported successfully!")
print(f"Scanpy version: {sc.__version__}")
print(f"Squidpy version: {sq.__version__}")
