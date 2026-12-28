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
from itertools import combinations

def build_lipid_network(lipidome, method="spearman", r_threshold=0.6,
                        min_component=3):
    """Construct a lipid co-regulation network from a sample x species matrix."""
    corr = lipidome.corr(method=method)               # species x species
    species = corr.columns.tolist()

    G = nx.Graph()
    G.add_nodes_from(species)
    for a, b in combinations(species, 2):
        r = corr.loc[a, b]
        if abs(r) >= r_threshold:
            G.add_edge(a, b, weight=abs(r), sign=np.sign(r))

    # Keep every component big enough to be a module, NOT just the largest.
    # Keeping only the largest deleted half of this network: on the simulated
    # panel it retained 11 species of 22 and discarded both the sphingolipid
    # component (ceramides and sphingomyelins) and the phospholipid component.
    # Ceramides are the lipotoxic mediators this section is written about, so
    # the filter removed the module the analysis exists to find, and the hub
    # that follows reached the table in 1 run out of 100.
    if G.number_of_edges():
        comps = sorted(nx.connected_components(G), key=len, reverse=True)
        keep = [c for c in comps if len(c) >= min_component]
        dropped = [c for c in comps if len(c) < min_component]
        if dropped:
            print(f"  dropped {sum(len(c) for c in dropped)} species in "
                  f"{len(dropped)} component(s) smaller than {min_component}")
        if keep:
            G = G.subgraph(set().union(*keep)).copy()
    print(f"Lipid network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges "
          f"(|r| >= {r_threshold}, {method})")
    return G, corr

def annotate_nodes(G, annotation):
    """Attach lipid class / structural attributes to network nodes."""
    for n in G.nodes():
        if n in annotation.index:
            G.nodes[n]["class"]   = annotation.loc[n, "class"]
            G.nodes[n]["carbons"] = int(annotation.loc[n, "carbons"])
            G.nodes[n]["db"]      = int(annotation.loc[n, "db"])
    return G

def detect_lipid_modules(G):
    """Greedy modularity communities -> lipid co-regulation modules."""
    communities = nx.community.greedy_modularity_communities(G, weight="weight")
    modules = {f"M{i+1}": sorted(c) for i, c in enumerate(communities)}
    for name, members in modules.items():
        classes = [G.nodes[m].get("class", "?") for m in members]
        top = pd.Series(classes).value_counts().head(2).to_dict()
        print(f"{name}: {len(members)} lipids | dominant classes: {top}")
    return modules

G, corr = build_lipid_network(lipidome, method="spearman", r_threshold=0.6)
G = annotate_nodes(G, annotation)
modules = detect_lipid_modules(G)
