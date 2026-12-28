# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.1 Spatial Transcriptomics and Proteomics > 7.1.3 MERFISH, seqFISH, and Spatial Barcoding > Comparison of Spatial Transcriptomics Platforms
# Source file: section_7_1_spatial_transcriptomics_proteomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def compare_spatial_platforms():
    """
    Generate comparison table of spatial transcriptomics platforms.
    """
    comparison = pd.DataFrame({
        'Platform': ['Visium', 'Visium HD', 'MERFISH (Vizgen)', 'CosMx (Nanostring)', 
                    'Xenium (10x)', 'IMC (Proteomics)', 'CODEX (Proteomics)'],
        'Resolution': ['55 μm spots\n(1-10 cells)', '2 μm bins\n(subcellular)', 
                      '~150 nm\n(single-molecule)', '~200 nm\n(single-molecule)', 
                      '~200 nm\n(single-molecule)', '1 μm\n(subcellular)', 
                      '1 μm\n(subcellular)'],
        'Throughput': ['~18,000-25,000 genes\n(transcriptome)', '~18,000 genes\n(FFPE)', 
                      '500-10,000 genes\n(panel-based)', '1,000-6,000 genes\n(panel-based)', 
                      '300-5,000 genes\n(panel-based)', '40-50 proteins\n(panel-based)', 
                      '40-60 proteins\n(panel-based)'],
        'Tissue': ['FF/FFPE', 'FF/FFPE/FxF', 'FF', 'FF/FFPE', 'FF/FFPE', 'FFPE', 'FF/FFPE'],
        'Assay Time': ['1 day', '1 day', '2-3 days\n(imaging)', '2-3 days\n(imaging)', 
                      '1-2 days', '4-6 hrs\n(ablation)', '2-3 days\n(cycles)'],
        'Cost/Sample': ['$1,000', '$1,500', '$3,000-5,000', '$2,000-4,000', 
                       '$1,500-3,000', '$500-1,000', '$800-1,500'],
        'Best For': ['Whole-transcriptome\ntissue mapping', 'Subcellular\ntranscriptomics', 
                    'High-plex\nsingle-molecule', 'Targeted\nsingle-cell', 
                    'Balanced\nthroughput/resolution', 'Protein networks\nFFPE', 
                    'Iterative\nprotein imaging']
    })
    
    print("=== Spatial Omics Platform Comparison ===\n")
    print(comparison.to_string(index=False))
    
    return comparison

comparison_table = compare_spatial_platforms()
