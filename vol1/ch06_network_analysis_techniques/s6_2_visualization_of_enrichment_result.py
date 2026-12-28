# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.2 GO and KEGG Pathway Enrichment > Visualization of Enrichment Results
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

def plot_enrichment_results(go_results, kegg_results, top_n=10):
    """
    Visualize GO and KEGG enrichment as bar plots.
    """
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    
    # GO enrichment plot
    ax1 = axes[0]
    go_top = sorted(go_results, key=lambda x: x['p_adjusted'])[:top_n]
    go_terms = [r['GO_term'][:40] for r in go_top]  # Truncate long names
    go_pvalues = [-np.log10(r['p_adjusted']) for r in go_top]
    
    bars1 = ax1.barh(range(len(go_terms)), go_pvalues, color='steelblue', alpha=0.7, edgecolor='black')
    ax1.set_yticks(range(len(go_terms)))
    ax1.set_yticklabels(go_terms)
    ax1.set_xlabel('-log10(FDR)', fontsize=12)
    ax1.set_title('Top GO Terms', fontsize=14, fontweight='bold')
    ax1.axvline(-np.log10(0.05), color='red', linestyle='--', linewidth=1, label='FDR = 0.05')
    ax1.legend()
    ax1.grid(axis='x', alpha=0.3)
    
    # KEGG enrichment plot
    ax2 = axes[1]
    kegg_top = sorted(kegg_results, key=lambda x: x['p_adjusted'])[:top_n]
    kegg_pathways = [r['pathway_name'][:40] for r in kegg_top]
    kegg_pvalues = [-np.log10(r['p_adjusted']) for r in kegg_top]
    
    bars2 = ax2.barh(range(len(kegg_pathways)), kegg_pvalues, color='coral', alpha=0.7, edgecolor='black')
    ax2.set_yticks(range(len(kegg_pathways)))
    ax2.set_yticklabels(kegg_pathways)
    ax2.set_xlabel('-log10(FDR)', fontsize=12)
    ax2.set_title('Top KEGG Pathways', fontsize=14, fontweight='bold')
    ax2.axvline(-np.log10(0.05), color='red', linestyle='--', linewidth=1, label='FDR = 0.05')
    ax2.legend()
    ax2.grid(axis='x', alpha=0.3)
    
    plt.tight_layout()
    plt.show()

# Visualize
plot_enrichment_results(go_enrichment, kegg_enrichment, top_n=10)
