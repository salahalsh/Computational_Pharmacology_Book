# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.3 Integrating Spatial with Bulk and Single-Cell Data > 7.3.5 Multi-Modal Integration: Spatial + Proteomics
# Source file: section_7_3_integrating_spatial_singlecell.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

def register_serial_sections(coords_rna, coords_protein, method='procrustes'):
    """
    Register spatial coordinates between serial sections (RNA + Protein).
    
    Parameters
    ----------
    coords_rna : ndarray
        Spatial coordinates from RNA section (N × 2)
    coords_protein : ndarray
        Spatial coordinates from protein section (M × 2)
    method : str
        Registration method: 'procrustes', 'affine', 'rigid'
    
    Returns
    -------
    coords_protein_registered : ndarray
        Transformed protein coordinates aligned to RNA space
    """
    from scipy.spatial import procrustes
    
    if method == 'procrustes':
        # Procrustes analysis: find optimal rotation/scaling/translation
        # (Requires matching landmarks or nearest neighbors)
        
        # Simplified: assume we have matched points (in practice, use landmarks or mutual nearest neighbors)
        # For demonstration, use simple transformation
        
        print("Registering serial sections using Procrustes analysis...")
        print(f"RNA section: {coords_rna.shape[0]} spots")
        print(f"Protein section: {coords_protein.shape[0]} cells")
        
        # Placeholder transformation (identity)
        coords_protein_registered = coords_protein.copy()
        
        print("Registration complete (simplified example)")
        print("In practice: use landmark-based or intensity-based registration")
        
        return coords_protein_registered
    
    else:
        raise NotImplementedError(f"Method {method} not implemented")

def integrate_multimodal(adata_rna, adata_protein, distance_threshold=50):
    """
    Integrate spatial transcriptomics (RNA) with spatial proteomics (Protein).
    
    Parameters
    ----------
    adata_rna : AnnData
        Spatial transcriptomics data
    adata_protein : AnnData
        Spatial proteomics data (e.g., IMC)
    distance_threshold : float
        Maximum distance (μm) for matching RNA spots to protein cells
    
    Returns
    -------
    integrated_data : DataFrame
        Integrated RNA + Protein measurements
    """
    from scipy.spatial.distance import cdist
    
    coords_rna = adata_rna.obsm['spatial']
    coords_protein = adata_protein.obsm['spatial']
    
    # Register coordinates (if serial sections)
    coords_protein_reg = register_serial_sections(coords_rna, coords_protein)
    
    # Calculate pairwise distances
    dist_matrix = cdist(coords_rna, coords_protein_reg, metric='euclidean')
    
    # For each RNA spot, find nearest protein cell(s) within threshold
    integrated_list = []
    
    for rna_idx in range(len(coords_rna)):
        distances = dist_matrix[rna_idx, :]
        nearby_protein_idx = np.where(distances <= distance_threshold)[0]
        
        if len(nearby_protein_idx) > 0:
            # Aggregate protein measurements from nearby cells
            protein_data = adata_protein[nearby_protein_idx].to_df().mean(axis=0)
            
            # Combine with RNA data
            rna_data = adata_rna[rna_idx].to_df().iloc[0]
            
            integrated_row = pd.concat([rna_data, protein_data])
            integrated_row.name = adata_rna.obs_names[rna_idx]
            integrated_list.append(integrated_row)
    
    integrated_data = pd.DataFrame(integrated_list)
    
    print(f"\n=== Multi-Modal Integration ===")
    print(f"Integrated {len(integrated_data)} spots/cells")
    print(f"RNA features: {adata_rna.n_vars}")
    print(f"Protein features: {adata_protein.n_vars}")
    print(f"Total integrated features: {integrated_data.shape[1]}")
    
    return integrated_data

print("\n=== Multi-Modal Integration ===")
print("Integrating Spatial Transcriptomics (RNA) + Spatial Proteomics (Protein)")
print("Usage:")
print("integrated = integrate_multimodal(adata_rna, adata_protein, distance_threshold=50)")
