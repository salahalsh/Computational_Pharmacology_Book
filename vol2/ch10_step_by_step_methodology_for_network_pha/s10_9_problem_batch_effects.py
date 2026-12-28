# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.5 Batch Effects and Confounders > Problem: Batch Effects
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import matplotlib.pyplot as plt

import seaborn as sns
from sklearn.decomposition import PCA

def detect_batch_effects(data, batch_labels, treatment_labels):
    """
    Visualize potential batch effects using PCA
    """
    # PCA
    pca = PCA(n_components=2)
    pca_coords = pca.fit_transform(data)
    
    # Create dataframe
    pca_df = pd.DataFrame({
        'PC1': pca_coords[:, 0],
        'PC2': pca_coords[:, 1],
        'Batch': batch_labels,
        'Treatment': treatment_labels
    })
    
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    
    # Color by batch
    ax1 = axes[0]
    for batch in pca_df['Batch'].unique():
        subset = pca_df[pca_df['Batch'] == batch]
        ax1.scatter(subset['PC1'], subset['PC2'], 
                   label=f'Batch {batch}', s=100, alpha=0.6)
    ax1.set_xlabel(f'PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)', fontsize=12)
    ax1.set_ylabel(f'PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)', fontsize=12)
    ax1.set_title('A. Colored by Batch\n(Should be mixed if no batch effect)',
                  fontsize=12, fontweight='bold')
    ax1.legend()
    ax1.grid(alpha=0.3)
    
    # Color by treatment
    ax2 = axes[1]
    for treatment in pca_df['Treatment'].unique():
        subset = pca_df[pca_df['Treatment'] == treatment]
        ax2.scatter(subset['PC1'], subset['PC2'],
                   label=treatment, s=100, alpha=0.6)
    ax2.set_xlabel(f'PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)', fontsize=12)
    ax2.set_ylabel(f'PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)', fontsize=12)
    ax2.set_title('B. Colored by Treatment\n(Should be separated)',
                  fontsize=12, fontweight='bold')
    ax2.legend()
    ax2.grid(alpha=0.3)
    
    plt.tight_layout()
    plt.savefig('batch_effect_detection.png', dpi=300)
    
    print("="*80)
    print("BATCH EFFECT DETECTION")
    print("="*80)
    print(f"Total samples: {len(data)}")
    print(f"Batches: {len(pca_df['Batch'].unique())}")
    print(f"PC1 variance explained: {pca.explained_variance_ratio_[0]*100:.1f}%")
    print(f"PC2 variance explained: {pca.explained_variance_ratio_[1]*100:.1f}%")
    
    # Check if batch explains more variance than treatment
    from sklearn.metrics import silhouette_score
    batch_silhouette = silhouette_score(pca_coords, batch_labels)
    treatment_silhouette = silhouette_score(pca_coords, treatment_labels)
    
    print(f"\nSilhouette scores (higher = better separation):")
    print(f"  Batch: {batch_silhouette:.3f}")
    print(f"  Treatment: {treatment_silhouette:.3f}")
    
    if batch_silhouette > treatment_silhouette:
        print("\n❌ WARNING: Batch effects detected!")
        print("   Batches separate better than treatments")
        print("   Recommendation: Apply batch correction (ComBat, limma)")
    else:
        print("\n✅ No obvious batch effects")
    
    print("="*80)
    print("✅ Visualization saved: batch_effect_detection.png")
    
    return pca_df, batch_silhouette, treatment_silhouette

# Example usage would require actual expression data
