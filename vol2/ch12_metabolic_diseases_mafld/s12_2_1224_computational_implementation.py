# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.2 Network Modeling of Liver Metabolism > 12.2.4 Computational Implementation: Building and Analyzing the Hepatic Network
# Source file: chapter_12_section_2_network_modeling_liver_metabolism.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
import pandas as pd
import numpy as np

# Directed, signed hepatic regulatory network (curated from section 12.2.1).
# (source, target, sign): +1 activates, -1 inhibits.
edges = [
    # --- Lipid module ---
    ("Insulin","SREBP1c",+1), ("SREBP1c","ACC",+1), ("SREBP1c","FAS",+1),
    ("SREBP1c","SCD1",+1), ("SREBP1c","ELOVL6",+1), ("ChREBP","FAS",+1),
    ("Glucose","ChREBP",+1), ("Fructose","ChREBP",+1),
    ("ACC","DNL_flux",+1), ("FAS","DNL_flux",+1), ("DNL_flux","Steatosis",+1),
    ("CD36","FA_uptake",+1), ("FA_uptake","Steatosis",+1),
    ("PPARa","CPT1",+1), ("CPT1","BetaOxidation",+1), ("BetaOxidation","Steatosis",-1),
    ("DGAT2","Steatosis",+1), ("MTP","VLDL_export",+1), ("VLDL_export","Steatosis",-1),
    ("PNPLA3","LipidDroplet_turnover",+1), ("LipidDroplet_turnover","Steatosis",-1),
    # --- Insulin/glucose module ---
    ("Insulin","IRS1",+1), ("IRS1","PI3K",+1), ("PI3K","Akt",+1),
    ("Akt","FOXO1",-1), ("FOXO1","Gluconeogenesis",+1), ("Akt","GSK3",-1),
    # --- Inflammation / stress module ---
    ("FFA_saturated","TLR4",+1), ("LPS","TLR4",+1), ("TLR4","NFkB",+1),
    ("NFkB","TNF",+1), ("NFkB","IL6",+1), ("TNF","JNK",+1),
    ("JNK","IRS1",-1),                       # inflammation -> insulin resistance
    ("Ceramide","PP2A",+1), ("PP2A","Akt",-1),
    ("ER_stress","JNK",+1), ("ER_stress","CHOP",+1), ("CHOP","Apoptosis",+1),
    ("ROS","PPARa",-1),                      # oxidative stress blunts oxidation
    ("Steatosis","Ceramide",+1), ("Steatosis","ROS",+1), ("Steatosis","ER_stress",+1),
    ("TGFb","HSC_activation",+1), ("HSC_activation","Fibrosis",+1),
    ("TNF","HSC_activation",+1),
]

G = nx.DiGraph()
for s, t, sign in edges:
    G.add_edge(s, t, sign=sign)
print(f"Hepatic regulatory network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

# ---- Centrality: recover the priority targets named in section 12.2.3 ----
def centrality_table(G, top_n=10):
    und = G.to_undirected()
    deg = dict(G.degree())
    btw = nx.betweenness_centrality(G)
    try:
        eig = nx.eigenvector_centrality_numpy(G.to_undirected())
    except Exception:
        eig = nx.eigenvector_centrality(und, max_iter=1000)
    df = pd.DataFrame({"degree": deg, "betweenness": btw, "eigenvector": eig})
    df["hub_score"] = df.rank(pct=True).mean(axis=1)
    return df.sort_values("hub_score", ascending=False).head(top_n)

print("\nTop hub / bottleneck nodes (priority targets):")
print(centrality_table(G).round(3).to_string())
