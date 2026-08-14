# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.6 The Gut Microbiome-Liver Axis as a Multi-Kingdom Network > 12.6.5 Keystone Taxa and Hub Metabolites
# Source file: chapter_12_section_6_gut_microbiome_liver_axis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def rank_axis_nodes(M):
    btw = nx.betweenness_centrality(M, weight="weight")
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
