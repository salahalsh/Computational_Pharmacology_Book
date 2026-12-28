# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.1 Spatial Transcriptomics and Proteomics > 7.1.2 Imaging Mass Cytometry (IMC) > Cell Phenotyping and Spatial Analysis
# Source file: section_7_1_spatial_transcriptomics_proteomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt

def cluster_cell_phenotypes(sc_data, protein_columns, n_clusters=10):
    """
    Cluster cells into phenotypes based on protein expression.
    
    Parameters
    ----------
    sc_data : DataFrame
        Single-cell data with protein expression
    protein_columns : list
        Column names of proteins to use for clustering
    n_clusters : int
        Number of phenotypic clusters
    
    Returns
    -------
    sc_data : DataFrame
        Data with added 'phenotype' column
    """
    from sklearn.preprocessing import StandardScaler
    from sklearn.cluster import KMeans
    
    # Extract protein expression
    X = sc_data[protein_columns].values
    
    # Standardize
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)
    
    # K-means clustering
    kmeans = KMeans(n_clusters=n_clusters, random_state=42)
    sc_data['phenotype'] = kmeans.fit_predict(X_scaled)
    
    print(f"Clustered cells into {n_clusters} phenotypes")
    print("\nCells per phenotype:")
    print(sc_data['phenotype'].value_counts().sort_index())
    
    return sc_data

def visualize_spatial_phenotypes(sc_data, figsize=(12, 10)):
    """
    Visualize spatial distribution of cell phenotypes.
    """
    fig, axes = plt.subplots(2, 2, figsize=figsize)
    
    # 1. Spatial distribution colored by phenotype
    ax = axes[0, 0]
    scatter = ax.scatter(sc_data['X'], sc_data['Y'], 
                        c=sc_data['phenotype'], 
                        s=2, alpha=0.8, cmap='tab10')
    ax.set_title('Cell Phenotypes (Spatial)', fontweight='bold')
    ax.set_xlabel('X coordinate (μm)')
    ax.set_ylabel('Y coordinate (μm)')
    ax.set_aspect('equal')
    plt.colorbar(scatter, ax=ax, label='Phenotype')
    
    # 2. Phenotype composition
    ax = axes[0, 1]
    phenotype_counts = sc_data['phenotype'].value_counts().sort_index()
    ax.bar(phenotype_counts.index, phenotype_counts.values, color='steelblue')
    ax.set_title('Phenotype Composition', fontweight='bold')
    ax.set_xlabel('Phenotype')
    ax.set_ylabel('Number of Cells')
    
    # 3. Example: CD45+ immune cells
    if 'CD45' in sc_data.columns:
        ax = axes[1, 0]
        sc_data_sorted = sc_data.sort_values('CD45')  # Plot low values first
        scatter = ax.scatter(sc_data_sorted['X'], sc_data_sorted['Y'],
                           c=sc_data_sorted['CD45'],
                           s=2, alpha=0.6, cmap='Reds')
        ax.set_title('CD45 Expression (Immune Marker)', fontweight='bold')
        ax.set_xlabel('X coordinate (μm)')
        ax.set_ylabel('Y coordinate (μm)')
        ax.set_aspect('equal')
        plt.colorbar(scatter, ax=ax, label='CD45 Intensity')
    
    # 4. Example: Tumor marker (if available)
    if 'PanCK' in sc_data.columns or 'CK' in sc_data.columns:
        ax = axes[1, 1]
        tumor_marker = 'PanCK' if 'PanCK' in sc_data.columns else 'CK'
        sc_data_sorted = sc_data.sort_values(tumor_marker)
        scatter = ax.scatter(sc_data_sorted['X'], sc_data_sorted['Y'],
                           c=sc_data_sorted[tumor_marker],
                           s=2, alpha=0.6, cmap='Blues')
        ax.set_title(f'{tumor_marker} Expression (Tumor)', fontweight='bold')
        ax.set_xlabel('X coordinate (μm)')
        ax.set_ylabel('Y coordinate (μm)')
        ax.set_aspect('equal')
        plt.colorbar(scatter, ax=ax, label=f'{tumor_marker} Intensity')
    
    plt.tight_layout()
    plt.show()

print("\n=== IMC Cell Phenotyping ===")
print("Workflow:")
print("1. cluster_cell_phenotypes(sc_data, protein_columns)")
print("2. visualize_spatial_phenotypes(sc_data)")
