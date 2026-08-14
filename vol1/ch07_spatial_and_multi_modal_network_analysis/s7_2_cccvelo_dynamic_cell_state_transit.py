# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.3 Advanced Methods: Diffusion and Dynamic Models > CCCvelo: Dynamic Cell State Transitions
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def infer_tf_activity_from_lr(adata, comm_network, tf_target_db, 
                               receiver_cell_type='T_cell'):
    """
    Infer transcription factor activity in receiver cells based on L-R signaling.
    
    Parameters
    ----------
    adata : AnnData
        Spatial data
    comm_network : DataFrame
        L-R communication network
    tf_target_db : DataFrame
        TF-target gene database (columns: ['TF', 'target', 'pathway'])
    receiver_cell_type : str
        Cell type to analyze (receiver of signals)
    
    Returns
    -------
    tf_activity : DataFrame
        TF activity scores per spot
    """
    # Filter communication targeting receiver cell type
    incoming_comm = comm_network[comm_network['receiver_type'] == receiver_cell_type].copy()
    
    # Aggregate ligand input per receiver spot
    # (Simplified: in practice, need to map cell types to spot IDs)
    
    print(f"\n=== TF Activity Inference for {receiver_cell_type} ===")
    print(f"Incoming signals: {len(incoming_comm)} L-R interactions")
    print(f"Top incoming pathways:")
    print(incoming_comm.groupby('pathway')['strength'].sum().sort_values(ascending=False).head(5))
    
    # Downstream TF activation (requires TF-target network integration)
    # Implementation depends on specific TF database (TRRUST, ChEA3, DoRothEA)
    
    print("\nNote: Complete TF activity inference requires:")
    print("1. L-R → signaling pathway mapping")
    print("2. Pathway → TF activation rules")
    print("3. TF-target gene regulatory network")
    print("4. Gene expression in receiver cells")
    print("\nSee STAN framework for complete implementation.")
    
    return incoming_comm

print("\n=== Dynamic CCC → TF Activity ===")
print("Usage: tf_activity = infer_tf_activity_from_lr(adata, comm_network, tf_db)")
