# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 4: Cell Type Deconvolution (30 minutes) > Step 4.2: Score Cell Type Signatures
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def score_cell_types(adata, cell_type_markers):
    """
    Score each spot for cell type signatures.
    
    Method: Calculate average expression of marker genes per spot.
    
    This is a SIMPLIFIED approach for tutorial purposes.
    For real analysis, use proper deconvolution (Section 7.3):
    - NNLS deconvolution
    - Cell2location
    - RCTD
    """
    print("\n" + "="*60)
    print("CELL TYPE SCORING")
    print("="*60)
    
    print("\n📌 Scoring spots for cell type signatures...")
    
    # For each cell type, calculate signature score
    for cell_type, markers in cell_type_markers.items():
        # Find markers that exist in dataset
        available_markers = [m for m in markers if m in adata.var_names]
        
        if len(available_markers) == 0:
            print(f"  ⚠️  {cell_type}: No markers found in dataset")
            adata.obs[f'{cell_type}_score'] = 0
            continue
        
        # Calculate mean expression of markers
        marker_expr = adata[:, available_markers].X
        if hasattr(marker_expr, 'toarray'):
            marker_expr = marker_expr.toarray()
        
        score = marker_expr.mean(axis=1)
        adata.obs[f'{cell_type}_score'] = score
        
        print(f"  ✓ {cell_type}: {len(available_markers)}/{len(markers)} markers found")
        print(f"      Mean score: {score.mean():.3f}")
    
    print(f"\n✓ Cell type scoring complete!")
    print(f"  Scores stored in adata.obs as '{cell_type}_score'")
    
    print("\n" + "="*60)
    
    return adata

# Score cell types
adata = score_cell_types(adata, cell_type_markers)
