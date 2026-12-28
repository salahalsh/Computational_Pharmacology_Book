# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 1: Environment Setup (15 minutes) > Step 1.2: Download Tutorial Dataset
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Visualize tissue in spatial context
import squidpy as sq

import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

# Left: Spots on tissue image
ax = axes[0]
sq.pl.spatial_scatter(adata, color='total_counts', size=1.5, ax=ax, show=False)
ax.set_title('Spatial Spots on Tissue', fontweight='bold', fontsize=14)

# Right: Just the spots (no image)
ax = axes[1]
ax.scatter(adata.obsm['spatial'][:, 0], adata.obsm['spatial'][:, 1], 
          s=5, c='steelblue', alpha=0.7)
ax.set_xlabel('X coordinate', fontweight='bold')
ax.set_ylabel('Y coordinate', fontweight='bold')
ax.set_title('Spot Coordinates', fontweight='bold', fontsize=14)
ax.set_aspect('equal')

plt.tight_layout()
plt.show()

print("\n✓ Visualization complete!")
print("You can see the tissue structure and spot locations")
