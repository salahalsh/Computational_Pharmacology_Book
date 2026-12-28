# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 4: Integrating Spatial Omics with Network Analysis > Step 2: Cell Type Annotation
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc
import squidpy as sq

def annotate_liver_cell_types(adata):
    """
    Annotate liver cell types using marker genes
    """
    # Liver cell type markers
    cell_type_markers = {
        'Hepatocytes': ['ALB', 'HP', 'APOA1', 'TTR'],
        'Cholangiocytes': ['KRT19', 'KRT7', 'SOX9'],
        'Hepatic_Stellate': ['ACTA2', 'COL1A1', 'PDGFRB'],
        'Kupffer_Cells': ['CD68', 'CD163', 'MARCO'],
        'LSECs': ['PECAM1', 'VWF', 'LYVE1'],  # Liver sinusoidal endothelial
        'Portal_Fibroblasts': ['DCN', 'LUM', 'COL3A1']
    }
    
    # Calculate marker scores for each cluster
    for cell_type, markers in cell_type_markers.items():
        # Filter to genes present in data
        present_markers = [m for m in markers if m in adata.var_names]
        
        if present_markers:
            sc.tl.score_genes(adata, present_markers, 
                            score_name=f'{cell_type}_score')
    
    # Assign cell type based on highest score
    score_columns = [f'{ct}_score' for ct in cell_type_markers.keys()]
    adata.obs['cell_type'] = adata.obs[score_columns].idxmax(axis=1).str.replace('_score', '')
    
    print("✅ Cell Type Annotation Complete")
    print("\nCell type distribution:")
    print(adata.obs['cell_type'].value_counts())
    
    # Visualize spatial distribution
    sq.pl.spatial_scatter(adata, color='cell_type', 
                         title='Spatial Cell Type Distribution',
                         save='_cell_types.png')
    
    return adata

# adata = annotate_liver_cell_types(adata)
