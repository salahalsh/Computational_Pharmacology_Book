# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.4 Lipotoxic Mediators as Network Hubs: Ceramides, DAG, and Saturated Lipids
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import networkx as nx

from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

def differential_lipids(lipidome, groups, case="MASH", control="Healthy"):
    """Welch t-test per species with BH-FDR; returns log2FC and q-values."""
    case_idx    = groups.index[groups == case]
    control_idx = groups.index[groups == control]
    results = []
    for sp in lipidome.columns:
        x = lipidome.loc[case_idx, sp]
        y = lipidome.loc[control_idx, sp]
        t, p = ttest_ind(x, y, equal_var=False, nan_policy="omit")
        log2fc = x.mean() - y.mean()          # already log2 scale
        results.append((sp, log2fc, p))
    res = pd.DataFrame(results, columns=["species", "log2FC", "p"]).set_index("species")
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    return res.sort_values("q")

groups = metadata.loc[lipidome.index, "group"]
dl = differential_lipids(lipidome, groups, case="MASH", control="Healthy")
sig_up = dl[(dl["q"] < 0.05) & (dl["log2FC"] > 0)].index

def lipotoxic_hubs(G, sig_up, annotation, top_n=15):
    """Rank differentially-elevated species by network centrality."""
    btw = nx.betweenness_centrality(G, weight="weight")
    deg = dict(G.degree(weight="weight"))
    rows = []
    for sp in sig_up:
        if sp in G:
            rows.append((sp,
                         annotation.loc[sp, "class"] if sp in annotation.index else "?",
                         deg.get(sp, 0.0), btw.get(sp, 0.0)))
    hubs = pd.DataFrame(rows, columns=["species", "class", "wdegree", "betweenness"])
    # Composite hub score: rank-normalized degree + betweenness
    for c in ["wdegree", "betweenness"]:
        hubs[c + "_rank"] = hubs[c].rank(pct=True)
    hubs["hub_score"] = hubs[["wdegree_rank", "betweenness_rank"]].mean(axis=1)
    return hubs.sort_values("hub_score", ascending=False).head(top_n)

hubs = lipotoxic_hubs(G, sig_up, annotation)
print("\nTop lipotoxic hub species (elevated in MASH & topologically central):")
print(hubs[["species", "class", "wdegree", "betweenness", "hub_score"]].to_string(index=False))
