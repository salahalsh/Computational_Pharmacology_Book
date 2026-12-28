# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.5 Stage 3: PPI Network Construction and Topological Analysis
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Requires: networkx, pandas, and mafld_genes / compound_targets from
# s12_7_1274_stage_2_target_prediction_and.py. Run stages 1 and 2 first in the
# same session. No random number generator is used, and both centrality
# measures below are exact, so the hub table is reproducible.

import pandas as pd

import networkx as nx

# STRING-style PPI edges among intersection targets (illustrative high-confidence set)
ppi_edges = [
    ("AKT1","PPARG"),("AKT1","SREBF1"),("AKT1","IL6"),("AKT1","TNF"),("AKT1","NFKB1"),
    ("AKT1","CASP3"),("AKT1","IRS1"),("PPARG","PPARA"),("PPARG","SREBF1"),("PPARG","FASN"),
    ("PPARG","CD36"),("SREBF1","FASN"),("SREBF1","SCD"),("SREBF1","ACACA"),
    ("TNF","IL6"),("TNF","NFKB1"),("TNF","PTGS2"),("TNF","NOS2"),("IL6","NFKB1"),
    ("NFKB1","PTGS2"),("NFKB1","TMEM173"),("TMEM173","TBK1"),("TBK1","NFKB1"),
    ("PPARA","CYP7A1"),("PPARA","SCD"),("CYP7A1","FXR_NR1H4"),
    ("TGFB1","COL1A1"),("TGFB1","TNF"),("ADIPOQ","AKT1"),("LEP","IL6"),
]
G = nx.Graph()
G.add_nodes_from(mafld_genes & compound_targets)
kept_edges = [(a,b) for a,b in ppi_edges if a in G and b in G]
G.add_edges_from(kept_edges)

# Say which curated interactions this node filter throws away. Without it the
# reader cannot tell a protein that has no interactions from one whose
# interactions were all discarded with its partner.
discarded = [(a,b) for a,b in ppi_edges if (a,b) not in kept_edges]
if discarded:
    missing_partners = sorted({g for e in discarded for g in e} - set(G.nodes()))
    print(f"PPI edges discarded because a partner is not an intersection "
          f"target: {len(discarded)} of {len(ppi_edges)}")
    print(f"  proteins involved: {', '.join(missing_partners)}")
    print("  TMEM173-TBK1 and TBK1-NFKB1 go this way, so STING appears in the "
          "network while the")
    print("  kinase it signals through does not. Read the STING module below "
          "as TMEM173 only.")

# keep giant component
components = sorted(nx.connected_components(G), key=len, reverse=True)
if len(components) > 1:
    orphans = sorted(n for c in components[1:] for n in c)
    print(f"\nIntersection targets outside the giant component, dropped here: "
          f"{', '.join(orphans)}")
G = G.subgraph(components[0]).copy()

def hub_analysis(G, top_n=8):
    deg = dict(G.degree())
    btw = nx.betweenness_centrality(G)
    clo = nx.closeness_centrality(G)
    df = pd.DataFrame({"degree":deg, "betweenness":btw, "closeness":clo})
    df["hub_score"] = (df.rank(pct=True).mean(axis=1))
    return df.sort_values("hub_score", ascending=False).head(top_n)

hubs = hub_analysis(G)
print(f"PPI network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")
print("\nHub targets (network control points):")
print(hubs.round(3).to_string())
