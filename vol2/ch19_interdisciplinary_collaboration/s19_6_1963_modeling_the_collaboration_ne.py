# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 19: Interdisciplinary Collaboration
# Section: 19.6 Case Study: Global Collaboration Networks > 19.6.3 Modeling the Collaboration Network
# Source file: chapter_19_section_6_case_study_global_collaboration_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

G = nx.Graph()
clusters = {"comp": [f"C{i}" for i in range(6)],    # computational biologists
            "clin": [f"M{i}" for i in range(6)],    # clinicians
            "chem": [f"X{i}" for i in range(6)]}    # medicinal chemists
for members in clusters.values():                   # dense collaboration within each discipline
    G.add_edges_from((a, b) for i, a in enumerate(members) for b in members[i+1:])

G.add_edges_from([("C0", "M0"), ("M0", "X0"), ("C1", "X1")])   # a few interdisciplinary bridges

bc = nx.betweenness_centrality(G)
connector = max(bc, key=bc.get)
print(f"Collaboration network: {G.number_of_nodes()} researchers, {nx.number_connected_components(G)} component(s)")
print("Top connectors by betweenness (interdisciplinary bridges):")
for r, v in sorted(bc.items(), key=lambda kv: -kv[1])[:3]:
    print(f"   {r}: {v:.3f}")

H = G.copy(); H.remove_node(connector)              # remove the top bridge
print(f"Remove top connector {connector}: components {nx.number_connected_components(G)} -> "
      f"{nx.number_connected_components(H)}")
