# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 4: Integrating Spatial Omics with Network Analysis > Step 5: Spatial Network Visualization
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import squidpy as sq

import networkx as nx

def visualize_spatial_network(adata, G, cell_type='Hepatocytes'):
    """
    Visualize network on spatial tissue context
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    
    # Filter to cell type spots
    adata_subset = adata[adata.obs['cell_type'] == cell_type]
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))
    
    # Panel A: Spatial gene expression
    # Show key network hub on tissue
    hub_gene = max(G.degree(), key=lambda x: x[1])[0]  # Highest degree
    
    sq.pl.spatial_scatter(adata_subset, color=hub_gene,
                         title=f'{hub_gene} Expression (Network Hub)',
                         ax=ax1, show=False)
    
    # Panel B: Network diagram
    pos = nx.spring_layout(G, k=0.5, seed=42)
    
    # Node colors by regulation
    node_colors = []
    for node in G.nodes():
        if G.nodes[node].get('regulation') == 'up':
            node_colors.append('#FF4444')  # Red = upregulated
        elif G.nodes[node].get('regulation') == 'down':
            node_colors.append('#4444FF')  # Blue = downregulated
        else:
            node_colors.append('#CCCCCC')  # Gray = no change
    
    # Node sizes by degree
    node_sizes = [G.degree(node) * 100 for node in G.nodes()]
    
    # Draw network
    nx.draw_networkx(G, pos, 
                     node_color=node_colors,
                     node_size=node_sizes,
                     with_labels=True,
                     font_size=8,
                     ax=ax2)
    
    ax2.set_title(f'{cell_type} Drug Response Network', fontsize=14, fontweight='bold')
    ax2.axis('off')
    
    # Legend
    up_patch = mpatches.Patch(color='#FF4444', label='Upregulated')
    down_patch = mpatches.Patch(color='#4444FF', label='Downregulated')
    ax2.legend(handles=[up_patch, down_patch], loc='upper right')
    
    plt.tight_layout()
    plt.savefig(f'spatial_network_{cell_type}.png', dpi=300, bbox_inches='tight')
    
    print(f"✅ Spatial Network Visualization Complete")
    
    return fig

# fig = visualize_spatial_network(adata_treated, G_hepatocytes, 'Hepatocytes')
