# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.3 From Lipid Species to Lipid Networks: Reconstruction Methods
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import networkx as nx

from sklearn.covariance import GraphicalLassoCV
from sklearn.preprocessing import StandardScaler

def partial_correlation_network(lipidome, edge_threshold=0.05):
    """Estimate a sparse partial-correlation (GGM) lipid network via graphical lasso."""
    X = StandardScaler().fit_transform(lipidome.values)
    model = GraphicalLassoCV(max_iter=200).fit(X)
    precision = model.precision_                      # inverse covariance
    d = np.sqrt(np.diag(precision))
    # partial correlation = -P_ij / sqrt(P_ii * P_jj)
    pcorr = -precision / np.outer(d, d)
    np.fill_diagonal(pcorr, 0.0)
    pcorr = pd.DataFrame(pcorr, index=lipidome.columns, columns=lipidome.columns)

    G = nx.Graph()
    G.add_nodes_from(lipidome.columns)
    sp = lipidome.columns.tolist()
    for i in range(len(sp)):
        for j in range(i+1, len(sp)):
            r = pcorr.iloc[i, j]
            if abs(r) >= edge_threshold:
                G.add_edge(sp[i], sp[j], weight=abs(r), sign=np.sign(r))
    print(f"GGM network: {G.number_of_nodes()} nodes, {G.number_of_edges()} direct edges")
    return G, pcorr

G_ggm, pcorr = partial_correlation_network(lipidome)
# Compare: direct-dependence edges are a sparse subset of correlation edges
shared = set(G_ggm.edges()) & set(G.edges())
print(f"Correlation edges: {G.number_of_edges()}, GGM edges: {G_ggm.number_of_edges()}, "
      f"shared: {len(shared)} (GGM removes transitive links)")
