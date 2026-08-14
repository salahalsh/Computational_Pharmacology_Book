# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.6 The Gut Microbiome-Liver Axis as a Multi-Kingdom Network > 12.6.4 Constructing Host-Microbe Multi-Kingdom Networks
# Source file: chapter_12_section_6_gut_microbiome_liver_axis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

def cross_omics_edges(layer_a, layer_b, label_a, label_b, q_cut=0.05, r_min=0.3):
    """Significant cross-layer Spearman associations as network edges."""
    edges, pvals, cache = [], [], []
    for fa in layer_a.columns:
        for fb in layer_b.columns:
            r, p = spearmanr(layer_a[fa], layer_b[fb])
            cache.append((fa, fb, r)); pvals.append(p)
    q = multipletests(pvals, method="fdr_bh")[1]
    for (fa, fb, r), qv in zip(cache, q):
        if qv < q_cut and abs(r) >= r_min:
            edges.append((f"{label_a}:{fa}", f"{label_b}:{fb}",
                          {"weight": abs(r), "sign": float(np.sign(r)), "q": float(qv)}))
    return edges

# Align samples across layers
idx = taxa_clr.index
metab = metab_df.loc[idx]; host = host_df.loc[idx]

edges  = cross_omics_edges(taxa_clr, metab, "taxon", "metab")
edges += cross_omics_edges(metab,    host,  "metab", "host")

M = nx.Graph()
M.add_edges_from(edges)
for n in M.nodes():
    M.nodes[n]["layer"] = n.split(":")[0]
print(f"Multi-kingdom network: {M.number_of_nodes()} nodes across "
      f"{len(set(nx.get_node_attributes(M,'layer').values()))} layers, "
      f"{M.number_of_edges()} cross-layer edges")

# Report the taxon -> metabolite -> host paths (mechanistic chains)
def axis_paths(M, source_layer="taxon", target_layer="host", max_len=3):
    sources = [n for n,d in M.nodes(data=True) if d["layer"]==source_layer]
    targets = [n for n,d in M.nodes(data=True) if d["layer"]==target_layer]
    chains = []
    for s in sources:
        for t in targets:
            if nx.has_path(M, s, t):
                p = nx.shortest_path(M, s, t, weight=None)
                if len(p) <= max_len+1:
                    chains.append(p)
    return chains

for chain in axis_paths(M)[:12]:
    print("  " + " -> ".join(c.split(":")[1] for c in chain))
