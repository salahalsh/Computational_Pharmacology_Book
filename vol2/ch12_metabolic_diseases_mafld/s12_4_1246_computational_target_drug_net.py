# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.4 The Druggable Target Landscape and Emerging Therapeutics for MAFLD > 12.4.6 Computational Target-Drug Network Mapping and Combination Design
# Source file: chapter_12_section_4_druggable_targets_therapeutics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import numpy as np
import networkx as nx

# Drug class -> disease module coverage (from Table 12.4 + section 12.4.2-12.4.4).
# Weight ~ strength of module engagement (0-1).
coverage = pd.DataFrame({
    "lipogenesis":   {"THR-b (resmetirom)":0.8,"pan-PPAR":0.7,"GLP-1":0.5,
                      "GIP/GLP-1":0.6,"FGF21":0.8,"ACC/DGAT2":0.9,"FXR":0.6},
    "beta_oxidation":{"THR-b (resmetirom)":0.9,"pan-PPAR":0.8,"GLP-1":0.3,
                      "GIP/GLP-1":0.4,"FGF21":0.8,"ACC/DGAT2":0.1,"FXR":0.2},
    "insulin_signaling":{"THR-b (resmetirom)":0.2,"pan-PPAR":0.7,"GLP-1":0.8,
                      "GIP/GLP-1":0.9,"FGF21":0.5,"ACC/DGAT2":0.1,"FXR":0.2},
    "inflammation":  {"THR-b (resmetirom)":0.3,"pan-PPAR":0.6,"GLP-1":0.5,
                      "GIP/GLP-1":0.5,"FGF21":0.4,"ACC/DGAT2":0.1,"FXR":0.5},
    "fibrosis":      {"THR-b (resmetirom)":0.5,"pan-PPAR":0.5,"GLP-1":0.4,
                      "GIP/GLP-1":0.5,"FGF21":0.6,"ACC/DGAT2":0.1,"FXR":0.4},
}).fillna(0.0)

# Module breadth: how many modules each drug meaningfully engages (weight >= 0.5)
breadth = (coverage >= 0.5).sum(axis=1).sort_values(ascending=False)
print("Drug-class module breadth (modules engaged at weight >= 0.5):")
print(breadth.to_string())

# Bipartite drug-module network; drug centrality = network reach
B = nx.Graph()
for drug in coverage.index:
    for mod in coverage.columns:
        if coverage.loc[drug, mod] >= 0.5:
            B.add_edge(f"D:{drug}", f"M:{mod}", weight=coverage.loc[drug, mod])
drug_deg = {n[2:]: d for n, d in B.degree(weight="weight") if n.startswith("D:")}
print("\nWeighted drug reach across the disease network:")
print(pd.Series(drug_deg).sort_values(ascending=False).round(2).to_string())
