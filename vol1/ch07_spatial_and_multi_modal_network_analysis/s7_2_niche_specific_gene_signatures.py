# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.2 Tissue Microenvironment Mapping > Niche-Specific Gene Signatures
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

import matplotlib.pyplot as plt

def identify_niche_signatures(adata, domain_col='spatial_domain', n_top_genes=50):
    """
    Identify gene signatures specific to each spatial domain/niche.
    
    Parameters
    ----------
    adata : AnnData
        Spatial data with domain annotations
    domain_col : str
        Column in adata.obs with domain labels
    n_top_genes : int
        Number of top marker genes per domain
    
    Returns
    -------
    markers : DataFrame
        Marker genes for each domain
    """
    # Differential expression: each domain vs. rest
    sc.tl.rank_genes_groups(adata, groupby=domain_col, method='wilcoxon', 
                            key_added='domain_markers')
    
    # Extract top markers
    markers_dict = {}
    for domain in adata.obs[domain_col].cat.categories:
        markers = sc.get.rank_genes_groups_df(adata, group=domain, key='domain_markers')
        markers = markers.head(n_top_genes)
        markers_dict[domain] = markers
    
    # Visualize top markers per domain
    sc.pl.rank_genes_groups_heatmap(adata, n_genes=10, groupby=domain_col,
                                    key='domain_markers', show_gene_labels=True,
                                    figsize=(12, 6), show=False)
    plt.title('Top Marker Genes per Spatial Domain', fontweight='bold')
    plt.tight_layout()
    plt.show()
    
    print("\n=== Niche-Specific Gene Signatures ===")
    for domain, markers in markers_dict.items():
        print(f"\nDomain {domain} - Top 10 markers:")
        print(markers[['names', 'logfoldchanges', 'pvals_adj']].head(10).to_string(index=False))
    
    return markers_dict

print("\n=== Niche Signature Identification ===")
print("Usage: markers = identify_niche_signatures(adata)")
