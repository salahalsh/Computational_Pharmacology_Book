# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.2 Network Modeling of Liver Metabolism > 12.2.4 Computational Implementation: Building and Analyzing the Hepatic Network
# Source file: chapter_12_section_2_network_modeling_liver_metabolism.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Runs standalone. Requires: networkx, pandas, numpy. No random number
# generator is used here, and the eigenvector centrality below is computed
# with a deterministic dense eigendecomposition, so the printed table is
# identical on every run and on every machine.
#
# This listing builds the network that the next listing
# (s12_2_1224_computational_implementation_02.py) screens for knockout
# effects. Figure 12.2B is drawn from that screen, not from this table.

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

# ---- Centrality: what the topology of THIS network actually ranks highest ----
#
# Read the next paragraph before you read the table.
#
# Section 12.2.3 names SREBP-1c, Akt, PPARa and FOXO1 (and, in the
# inflammation module, NFkB) as the high-centrality therapeutic priorities of
# MAFLD. That claim comes from the published literature on much larger hepatic
# networks, not from this 43-node teaching model. On this curated edge list the
# centrality ranking does NOT return those five nodes at the top, and the code
# below prints exactly where each of them lands so the gap is visible rather
# than asserted. The top of the table is instead dominated by the downstream
# phenotype node Steatosis and by the de novo lipogenesis chain that feeds it,
# because this model was curated to converge on Steatosis: a node that every
# module points into collects degree and betweenness by construction.
#
# The lesson is the one section 12.2.3 should be read with: a centrality
# ranking describes the graph you drew, not the biology. Change the boundary of
# the model (add the transcriptional targets of SREBP-1c, or drop the phenotype
# nodes) and the ranking moves. Treat topology as a hypothesis generator and
# check it against the curated pharmacology, which is what the knockout screen
# in the next listing does.

def eigenvector_centrality_deterministic(G):
    """Perron eigenvector of the undirected adjacency matrix.

    networkx.eigenvector_centrality_numpy relies on an ARPACK solve started
    from a random vector, so on this graph its near-tied values (and therefore
    the hub_score ranks built from them) changed from run to run. A dense
    symmetric eigendecomposition is deterministic and, at 43 nodes, free.
    """
    nodes = list(G.nodes())
    A = nx.to_numpy_array(G.to_undirected(), nodelist=nodes)
    values, vectors = np.linalg.eigh(A)
    principal = np.abs(vectors[:, int(np.argmax(values))])
    norm = np.linalg.norm(principal)
    if norm:
        principal = principal / norm
    return dict(zip(nodes, principal))

def centrality_table(G):
    """Rank every node by mean percentile across three centrality measures."""
    deg = dict(G.degree())                      # total degree on the digraph
    btw = nx.betweenness_centrality(G)          # directed shortest paths
    eig = eigenvector_centrality_deterministic(G)   # undirected Perron vector
    df = pd.DataFrame({"degree": deg, "betweenness": btw, "eigenvector": eig})
    df["hub_score"] = df.rank(pct=True).mean(axis=1)
    df = df.sort_values("hub_score", ascending=False)
    df["rank"] = np.arange(1, len(df) + 1)
    return df

ranked = centrality_table(G)
print("\nTop hub / bottleneck nodes by topology alone:")
print(ranked.head(10).round(3).to_string())

# The five nodes section 12.2.3 names, and where this network really puts them.
named = ["SREBP1c", "Akt", "PPARa", "FOXO1", "NFkB"]
print(f"\nWhere the targets named in section 12.2.3 rank, of {len(ranked)} nodes:")
print(ranked.loc[named, ["degree", "betweenness", "eigenvector",
                         "hub_score", "rank"]].round(3).to_string())
print("None of the five reaches the top of the ranking. The text's priority "
      "list rests on published hepatic networks and on the knockout screen "
      "in the next listing, not on the centrality of this teaching model.")
