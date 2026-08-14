# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.5 Computational Tools and Pipelines
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def complete_spatial_network_pipeline(adata, lr_database='cellchatdb', 
                                     cell_type_col='cell_type',
                                     distance_threshold=100):
    """
    Complete pipeline for spatial network reconstruction.
    
    Steps:
    1. Load L-R database
    2. Calculate spatial proximity
    3. Infer communication network
    4. Identify spatial domains
    5. Analyze regional networks
    6. Visualize results
    """
    print("=" * 60)
    print("SPATIAL NETWORK RECONSTRUCTION PIPELINE")
    print("=" * 60)
    
    # Step 1: Load L-R database
    print("\n[Step 1/6] Loading L-R database...")
    lr_db = load_lr_database(lr_database)
    
    # Step 2: Calculate proximity
    print("\n[Step 2/6] Calculating spatial proximity...")
    proximity_matrix = calculate_spatial_proximity(adata, distance_threshold, method='gaussian')
    
    # Step 3: Infer communication
    print("\n[Step 3/6] Inferring cell-cell communication...")
    comm_network = infer_lr_communication(adata, lr_db, proximity_matrix, 
                                         cell_type_col=cell_type_col)
    
    # Step 4: Identify spatial domains
    print("\n[Step 4/6] Identifying spatial domains...")
    adata = identify_spatial_domains(adata, n_domains=5, method='leiden')
    
    # Step 5: Regional network analysis
    print("\n[Step 5/6] Analyzing regional networks...")
    regional_stats = analyze_regional_networks(adata, comm_network, 
                                              domain_col='spatial_domain')
    
    # Step 6: Visualization
    print("\n[Step 6/6] Generating visualizations...")
    visualize_ccc_network(comm_network, top_n=15)
    visualize_spatial_domains(adata)
    
    print("\n" + "=" * 60)
    print("PIPELINE COMPLETE")
    print("=" * 60)
    
    return {
        'comm_network': comm_network,
        'proximity_matrix': proximity_matrix,
        'regional_stats': regional_stats,
        'adata': adata
    }

print("\n=== Complete Pipeline ===")
print("Usage: results = complete_spatial_network_pipeline(adata)")
