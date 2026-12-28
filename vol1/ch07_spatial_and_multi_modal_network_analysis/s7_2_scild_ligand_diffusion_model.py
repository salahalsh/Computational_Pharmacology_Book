# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.3 Advanced Methods: Diffusion and Dynamic Models > SCILD: Ligand Diffusion Model
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

def infer_diffusion_communication(adata, lr_pairs, cell_type_col='cell_type',
                                 diffusion_length=50, min_expression=0.1):
    """
    Infer communication using ligand diffusion model (SCILD-inspired).
    
    Parameters
    ----------
    adata : AnnData
        Spatial data
    lr_pairs : DataFrame
        L-R database
    cell_type_col : str
        Cell type column
    diffusion_length : float
        Ligand diffusion length scale (μm), controls decay rate
    min_expression : float
        Minimum expression threshold
    
    Returns
    -------
    comm_diffusion : DataFrame
        Communication network with diffusion-weighted strengths
    """
    coords = adata.obsm['spatial']
    cell_types = adata.obs[cell_type_col].values
    unique_types = np.unique(cell_types)
    X = adata.to_df()
    
    # Pairwise distances
    dist_matrix = cdist(coords, coords, metric='euclidean')
    
    # Diffusion kernel: exponential decay
    diffusion_matrix = np.exp(-dist_matrix / diffusion_length)
    np.fill_diagonal(diffusion_matrix, 0)
    
    communication_list = []
    
    for idx, row in lr_pairs.iterrows():
        ligand = row['ligand']
        receptor = row['receptor']
        
        if ligand not in X.columns or receptor not in X.columns:
            continue
        
        ligand_expr = X[ligand].values
        receptor_expr = X[receptor].values
        
        for sender_type in unique_types:
            for receiver_type in unique_types:
                if sender_type == receiver_type:
                    continue
                
                sender_mask = (cell_types == sender_type) & (ligand_expr >= min_expression)
                receiver_mask = (cell_types == receiver_type) & (receptor_expr >= min_expression)
                
                if sender_mask.sum() == 0 or receiver_mask.sum() == 0:
                    continue
                
                # Diffusion-based strength
                strength = 0
                for i in np.where(sender_mask)[0]:
                    for j in np.where(receiver_mask)[0]:
                        # Ligand concentration at j from i (with diffusion decay)
                        C_ij = ligand_expr[i] * diffusion_matrix[i, j]
                        # Binding strength
                        strength += C_ij * receptor_expr[j]
                
                # Normalize
                n_interactions = sender_mask.sum() * receiver_mask.sum()
                strength /= n_interactions
                
                if strength > 0:
                    communication_list.append({
                        'sender_type': sender_type,
                        'receiver_type': receiver_type,
                        'ligand': ligand,
                        'receptor': receptor,
                        'interaction': row['interaction_name'],
                        'pathway': row['pathway'],
                        'strength': strength
                    })
    
    comm_diffusion = pd.DataFrame(communication_list)
    
    print(f"\n=== Diffusion-Based Communication ===")
    print(f"Detected {len(comm_diffusion)} interactions with diffusion model")
    print(f"Diffusion length: {diffusion_length} μm")
    print(f"\nTop 5 interactions:")
    print(comm_diffusion.nlargest(5, 'strength')[
        ['sender_type', 'receiver_type', 'interaction', 'strength']])
    
    return comm_diffusion

print("\n=== Diffusion Model ===")
print("Usage: comm_diffusion = infer_diffusion_communication(adata, lr_db, diffusion_length=50)")
