# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.7 Stage 5: Compound-Target-Pathway Network Integration
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import networkx as nx

CTP = nx.Graph()
# compound -> target edges (restricted to intersection targets)
for _, r in ct.iterrows():
    if r["target"] in G:
        CTP.add_edge(f"C:{r['compound']}", f"T:{r['target']}")
# target -> pathway edges
for name, genes in pathways.items():
    for g in genes & set(G.nodes()):
        CTP.add_edge(f"T:{g}", f"P:{name}")

comp_deg = {n[2:]: d for n, d in CTP.degree() if n.startswith("C:")}
key_compounds = pd.Series(comp_deg).sort_values(ascending=False)
print("Key active compounds (by integrated-network degree):")
print(key_compounds.to_string())

# Which pathways does each top compound reach?
def compound_reach(CTP, compound):
    tgts = [n[2:] for n in CTP.neighbors(f"C:{compound}")]
    paths = set()
    for t in tgts:
        paths |= {n[2:] for n in CTP.neighbors(f"T:{t}") if n.startswith("P:")}
    return tgts, sorted(paths)

for c in key_compounds.head(3).index:
    tgts, paths = compound_reach(CTP, c)
    print(f"\n{c}: targets={tgts}\n  pathways reached: {paths}")
