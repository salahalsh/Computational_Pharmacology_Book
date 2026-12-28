# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.3 Step 7: Network Visualization > 7.5 Creating Multi-Panel Figures
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt

def plot_enrichment_bar(enrichment_df, top_n=10, fdr_threshold=0.05):
    """
    Create publication-quality bar chart of enriched pathways
    
    Parameters:
    -----------
    enrichment_df : pd.DataFrame
        Must have 'term_name' and 'fdr' columns
    top_n : int
        Number of top pathways to show
    fdr_threshold : float
        FDR cutoff for filtering
    """
    # Filter and select top pathways
    sig = enrichment_df[enrichment_df['fdr'] < fdr_threshold]
    sig = sig.sort_values('fdr').head(top_n)
    
    # Calculate -log10(FDR) for visualization
    sig['-log10(FDR)'] = -np.log10(sig['fdr'])
    
    # Create horizontal bar chart
    fig, ax = plt.subplots(figsize=(8, 6))
    
    y_pos = np.arange(len(sig))
    ax.barh(y_pos, sig['-log10(FDR)'], color='#4472C4')
    
    ax.set_yticks(y_pos)
    ax.set_yticklabels(sig['term_name'])
    ax.invert_yaxis()  # Top pathway at top
    
    ax.set_xlabel('-log10(FDR)', fontsize=12, fontweight='bold')
    ax.set_title(f'Top {top_n} Enriched Pathways', fontsize=14, fontweight='bold')
    
    # Add significance threshold line
    ax.axvline(-np.log10(0.05), color='red', linestyle='--', linewidth=1, 
               label='FDR = 0.05')
    ax.legend()
    
    # Format
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    plt.tight_layout()
    
    # Save
    plt.savefig('pathway_enrichment_bar.pdf', dpi=300, bbox_inches='tight')
    plt.savefig('pathway_enrichment_bar.png', dpi=300, bbox_inches='tight')
    
    print("✅ Bar chart saved: pathway_enrichment_bar.pdf/png")
    
    return fig

# Example usage:
fig = plot_enrichment_bar(kegg_results, top_n=10)
plt.show()
