# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.1 Spatial Transcriptomics and Proteomics > 7.1.3 MERFISH, seqFISH, and Spatial Barcoding > Working with MERFISH Data
# Source file: section_7_1_spatial_transcriptomics_proteomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import matplotlib.pyplot as plt

def load_merfish_data(csv_path):
    """
    Load MERFISH detected transcripts data.
    
    Parameters
    ----------
    csv_path : str
        Path to CSV with columns: ['gene', 'x', 'y', 'z', 'cell_id']
    
    Returns
    -------
    transcripts : DataFrame
        Transcript-level data (each row = one detected RNA molecule)
    """
    transcripts = pd.read_csv(csv_path)
    
    print(f"Loaded {len(transcripts):,} detected transcripts")
    print(f"Genes: {transcripts['gene'].nunique()}")
    print(f"Cells: {transcripts['cell_id'].nunique()}")
    print(f"\nSpatial extent:")
    print(f"  X: {transcripts['x'].min():.1f} - {transcripts['x'].max():.1f} μm")
    print(f"  Y: {transcripts['y'].min():.1f} - {transcripts['y'].max():.1f} μm")
    
    return transcripts

def aggregate_to_single_cell(transcripts):
    """
    Aggregate transcript counts to single-cell expression matrix.
    
    Parameters
    ----------
    transcripts : DataFrame
        Transcript-level data
    
    Returns
    -------
    sc_matrix : DataFrame
        Single-cell expression matrix (cells × genes)
    cell_coords : DataFrame
        Cell spatial coordinates
    """
    # Count transcripts per gene per cell
    sc_matrix = transcripts.groupby(['cell_id', 'gene']).size().unstack(fill_value=0)
    
    # Calculate cell centroids
    cell_coords = transcripts.groupby('cell_id').agg({
        'x': 'mean',
        'y': 'mean',
        'z': lambda z: z.mode()[0] if len(z) > 0 else z.iloc[0]  # Modal z-plane
    }).reset_index()
    
    print(f"\nSingle-cell matrix: {sc_matrix.shape[0]} cells × {sc_matrix.shape[1]} genes")
    print(f"Median transcripts per cell: {sc_matrix.sum(axis=1).median():.0f}")
    print(f"Median genes per cell: {(sc_matrix > 0).sum(axis=1).median():.0f}")
    
    return sc_matrix, cell_coords

def visualize_merfish_spatial(transcripts, gene_of_interest, figsize=(14, 6)):
    """
    Visualize spatial distribution of specific gene.
    
    Parameters
    ----------
    transcripts : DataFrame
        Transcript-level data
    gene_of_interest : str
        Gene name to visualize
    """
    fig, axes = plt.subplots(1, 2, figsize=figsize)
    
    # 1. All detected transcripts (sample for speed)
    ax = axes[0]
    sample = transcripts.sample(n=min(10000, len(transcripts)), random_state=42)
    ax.scatter(sample['x'], sample['y'], s=0.1, alpha=0.5, c='gray')
    ax.set_title('All Detected Transcripts (Sample)', fontweight='bold')
    ax.set_xlabel('X coordinate (μm)')
    ax.set_ylabel('Y coordinate (μm)')
    ax.set_aspect('equal')
    
    # 2. Specific gene
    ax = axes[1]
    gene_data = transcripts[transcripts['gene'] == gene_of_interest]
    
    # Background: all other transcripts
    other_data = transcripts[transcripts['gene'] != gene_of_interest].sample(
        n=min(5000, len(transcripts) - len(gene_data)), random_state=42)
    ax.scatter(other_data['x'], other_data['y'], s=0.1, alpha=0.3, c='lightgray')
    
    # Foreground: gene of interest
    ax.scatter(gene_data['x'], gene_data['y'], s=1, alpha=0.8, c='red')
    ax.set_title(f'{gene_of_interest} Expression ({len(gene_data)} molecules)', 
                fontweight='bold')
    ax.set_xlabel('X coordinate (μm)')
    ax.set_ylabel('Y coordinate (μm)')
    ax.set_aspect('equal')
    
    plt.tight_layout()
    plt.show()

# Simulated example
print("\n=== MERFISH Data Analysis ===")
print("(Code ready for actual MERFISH data)")
print("\nTypical workflow:")
print("1. transcripts = load_merfish_data('detected_transcripts.csv')")
print("2. sc_matrix, cell_coords = aggregate_to_single_cell(transcripts)")
print("3. visualize_merfish_spatial(transcripts, 'GAPDH')")
print("\nMERFISH provides subcellular transcript localization (molecule-level)")
