# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 4: Cell Type Deconvolution (30 minutes) > Step 4.1: Load or Create Single-Cell Reference
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def create_simple_reference():
    """
    Create a simple cell type reference for demonstration.
    
    In real analysis, you would:
    1. Download matching scRNA-seq data from GEO/ArrayExpress
    2. Or use public atlases (Human Cell Atlas, Tabula Sapiens)
    
    For this tutorial, we'll create a simplified reference.
    """
    print("\n" + "="*60)
    print("CELL TYPE REFERENCE")
    print("="*60)
    
    print("\n📌 Creating simplified cell type reference...")
    print("  (In real analysis: use matching scRNA-seq data)")
    
    # Simple reference: mean expression of marker genes per cell type
    # These are example markers for breast tissue
    
    cell_types = {
        'Tumor': ['KRT8', 'KRT18', 'EPCAM', 'MKI67'],
        'Fibroblast': ['COL1A1', 'COL3A1', 'DCN', 'ACTA2'],
        'T_cell': ['CD3D', 'CD3E', 'CD8A', 'CD4'],
        'B_cell': ['CD79A', 'CD79B', 'MS4A1'],
        'Macrophage': ['CD68', 'CD163', 'CD14'],
        'Endothelial': ['PECAM1', 'VWF', 'CDH5']
    }
    
    print(f"\n📊 Reference Cell Types:")
    for cell_type, markers in cell_types.items():
        print(f"  • {cell_type}: {', '.join(markers[:3])}...")
    
    print(f"\n  Total: {len(cell_types)} cell types")
    print(f"\n⚠️  NOTE: In real analysis, build reference from scRNA-seq!")
    print(f"  See Section 7.3 for complete deconvolution methods")
    
    print("\n" + "="*60)
    
    return cell_types

# Create reference
cell_type_markers = create_simple_reference()
