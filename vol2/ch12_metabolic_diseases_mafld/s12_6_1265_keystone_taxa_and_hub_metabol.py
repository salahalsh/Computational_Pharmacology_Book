# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.6 The Gut Microbiome-Liver Axis as a Multi-Kingdom Network > 12.6.5 Keystone Taxa and Hub Metabolites
# Source file: chapter_12_section_6_gut_microbiome_liver_axis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import networkx as nx

def rank_axis_nodes(M):
    # networkx reads `weight` as a DISTANCE when it finds shortest paths, and
    # the edge weight here is |rho|, a SIMILARITY. Passing it directly made a
    # strong correlation the long way round, so the shipped ranking carried the
    # signature of the error: butyrate and LPS, the two highest-degree
    # metabolites, both scored betweenness of exactly 0.000. Converting to a
    # distance first reverses the ranking.
    for _, _, d in M.edges(data=True):
        if not 0.0 <= d["weight"] <= 1.0:
            raise ValueError("edge weight %r is not an absolute correlation; "
                             "the 1 - |rho| conversion below assumes it is"
                             % d["weight"])
        d["distance"] = 1.0 - d["weight"]
    btw = nx.betweenness_centrality(M, weight="distance")
    deg = dict(M.degree(weight="weight"))
    rows = [(n, M.nodes[n]["layer"], deg[n], btw[n]) for n in M.nodes()]
    df = pd.DataFrame(rows, columns=["node","layer","wdegree","betweenness"])
    df["hub_score"] = (df["wdegree"].rank(pct=True) +
                       df["betweenness"].rank(pct=True)) / 2
    return df.sort_values("hub_score", ascending=False)

ranked = rank_axis_nodes(M)
print("Keystone taxa:")
print(ranked[ranked.layer=="taxon"].head(5).to_string(index=False))
print("\nHub metabolites:")
print(ranked[ranked.layer=="metab"].head(5).to_string(index=False))
