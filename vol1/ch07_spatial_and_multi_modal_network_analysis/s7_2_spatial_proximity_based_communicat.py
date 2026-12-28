# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.1 Cell-Cell Communication Networks > Spatial Proximity-Based Communication Inference
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

def calculate_spatial_proximity(adata, distance_threshold=100, method='threshold'):
    """
    Calculate spatial proximity matrix between spots/cells.
    
    Parameters
    ----------
    adata : AnnData
        Spatial transcriptomics data with adata.obsm['spatial']
    distance_threshold : float
        Maximum distance for interaction (μm) for threshold method
    method : str
        'threshold', 'knn', 'gaussian'
    
    Returns
    -------
    proximity_matrix : ndarray
        Proximity weights (n_spots × n_spots), 0=no interaction, 1=max interaction
    """
    coords = adata.obsm['spatial']
    n_spots = len(coords)
    
    # Pairwise distances
    dist_matrix = cdist(coords, coords, metric='euclidean')
    
    if method == 'threshold':
        # Binary: 1 if within threshold, 0 otherwise
        proximity_matrix = (dist_matrix <= distance_threshold).astype(float)
        np.fill_diagonal(proximity_matrix, 0)  # No self-interaction
    
    elif method == 'knn':
        # K-nearest neighbors
        k = int(distance_threshold)  # Reuse parameter as K
        proximity_matrix = np.zeros_like(dist_matrix)
        for i in range(n_spots):
            # Get K nearest neighbors (excluding self)
            neighbors = np.argsort(dist_matrix[i])[1:k+1]
            proximity_matrix[i, neighbors] = 1
    
    elif method == 'gaussian':
        # Gaussian kernel: weight decays with distance
        sigma = distance_threshold / 3  # 3-sigma rule
        proximity_matrix = np.exp(-dist_matrix**2 / (2 * sigma**2))
        np.fill_diagonal(proximity_matrix, 0)
        # Normalize to [0, 1]
        proximity_matrix /= proximity_matrix.max()
    
    else:
        raise ValueError(f"Unknown method: {method}")
    
    print(f"Proximity matrix: {n_spots} × {n_spots}")
    print(f"Method: {method}, Threshold: {distance_threshold}")
    print(f"Mean neighbors per spot: {proximity_matrix.sum(axis=1).mean():.1f}")
    print(f"Sparsity: {(proximity_matrix == 0).sum() / proximity_matrix.size * 100:.1f}%")
    
    return proximity_matrix

def infer_lr_communication(adata, lr_pairs, proximity_matrix, 
                           cell_type_col='cell_type', min_expression=0.1):
    """
    Infer ligand-receptor communication between cell types.
    
    Parameters
    ----------
    adata : AnnData
        Spatial data with gene expression
    lr_pairs : DataFrame
        L-R database
    proximity_matrix : ndarray
        Spatial proximity weights
    cell_type_col : str
        Column in adata.obs with cell type annotations
    min_expression : float
        Minimum expression level (normalized counts) for L/R to be considered active
    
    Returns
    -------
    comm_network : DataFrame
        Communication network: sender_type, receiver_type, ligand, receptor, strength
    """
    # Get cell type labels
    cell_types = adata.obs[cell_type_col].values
    unique_types = np.unique(cell_types)
    
    # Expression matrix (spots × genes)
    X = adata.to_df()  # Assumes adata.X is normalized/log-transformed
    
    communication_list = []
    
    for idx, row in lr_pairs.iterrows():
        ligand = row['ligand']
        receptor = row['receptor']
        
        # Check if genes are in dataset
        if ligand not in X.columns or receptor not in X.columns:
            continue
        
        ligand_expr = X[ligand].values
        receptor_expr = X[receptor].values
        
        # For each sender-receiver cell type pair
        for sender_type in unique_types:
            for receiver_type in unique_types:
                # Skip self-self communication for now
                if sender_type == receiver_type:
                    continue
                
                # Sender cells (express ligand)
                sender_mask = (cell_types == sender_type) & (ligand_expr >= min_expression)
                # Receiver cells (express receptor)
                receiver_mask = (cell_types == receiver_type) & (receptor_expr >= min_expression)
                
                if sender_mask.sum() == 0 or receiver_mask.sum() == 0:
                    continue
                
                # Communication strength: 
                # Sum of (ligand_expr * receptor_expr * proximity_weight) 
                # across all sender-receiver pairs
                strength = 0
                for i in np.where(sender_mask)[0]:
                    for j in np.where(receiver_mask)[0]:
                        if proximity_matrix[i, j] > 0:
                            strength += ligand_expr[i] * receptor_expr[j] * proximity_matrix[i, j]
                
                # Normalize by number of potential interactions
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
    
    comm_network = pd.DataFrame(communication_list)
    
    print(f"\n=== Communication Network ===")
    print(f"Detected {len(comm_network)} active L-R interactions")
    print(f"Cell type pairs: {comm_network.groupby(['sender_type', 'receiver_type']).size().shape[0]}")
    print(f"Top 5 strongest interactions:")
    print(comm_network.nlargest(5, 'strength')[['sender_type', 'receiver_type', 'interaction', 'strength']])
    
    return comm_network

# Simulated example workflow
print("\n=== Spatial CCC Inference Workflow ===")
print("(Code ready for actual spatial data)")
print("\n1. Calculate proximity:")
print("   proximity_matrix = calculate_spatial_proximity(adata, distance_threshold=100)")
print("\n2. Infer communication:")
print("   comm_network = infer_lr_communication(adata, lr_db, proximity_matrix)")
