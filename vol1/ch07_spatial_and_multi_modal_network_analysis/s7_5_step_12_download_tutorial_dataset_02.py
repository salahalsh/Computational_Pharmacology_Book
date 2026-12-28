# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 1: Environment Setup (15 minutes) > Step 1.2: Download Tutorial Dataset
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Download sample Visium data from 10x Genomics
# We'll use the Breast Cancer dataset (public data)

import scanpy as sc

import os
from urllib.request import urlretrieve

# Create data directory
os.makedirs('./data', exist_ok=True)

# Dataset URL (10x Genomics public data)
# Note: This is a placeholder - in practice, download from:
# https://www.10xgenomics.com/datasets/human-breast-cancer-ductal-carcinoma-in-situ-invasive-carcinoma-ffpe-1-standard-1-3-0

print("Downloading Visium dataset...")
print("Note: For this tutorial, we'll load the 10x Genomics human breast cancer dataset")
print("      Real data: visit https://www.10xgenomics.com/datasets")

# Load a genuine human breast cancer 10x Visium dataset (downloaded from 10x Genomics).
# This provides human (uppercase) gene symbols, so the 'MT-' filter and human cell-type
# markers used later in the tutorial work as intended.
adata = sc.datasets.visium_sge(sample_id="V1_Breast_Cancer_Block_A_Section_1")
adata.var_names_make_unique()

print(f"\n✓ Dataset loaded!")
print(f"  Observations (spots): {adata.n_obs}")
print(f"  Variables (genes): {adata.n_vars}")
print(f"  Spatial coordinates available: {'spatial' in adata.obsm}")
