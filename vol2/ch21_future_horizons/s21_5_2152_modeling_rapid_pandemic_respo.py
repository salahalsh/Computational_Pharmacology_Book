# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 21: Future Horizons
# Section: 21.5 Global Health Equity, Access, and Pandemic Preparedness > 21.5.2 Modeling Rapid Pandemic Response
# Source file: chapter_21_section_5_global_health_equity_pandemic.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

import numpy as np, networkx as nx
rng = np.random.default_rng(7)

# A new pathogen hijacks a set of host proteins (a "disease module") in the
# human interactome. We must find a therapy fast. Network repurposing ranks
# already-approved drugs by how network-close their targets are to the module;
# de novo screening searches blindly. Which finds true hits faster?
G = nx.barabasi_albert_graph(1000, 3, seed=7)          # human interactome
module = set(rng.choice(G.number_of_nodes(), 25, replace=False))   # hijacked host proteins

# neighborhood of the module = proteins a module-modulating drug should hit
neigh = set(module)
for m in module:
    neigh |= set(G.neighbors(m))

# 400 approved drugs, each hitting 1-3 proteins. A drug is a TRUE hit if any
# target lies in the module's neighborhood (it can perturb the hijacked module).
drugs = []
for _ in range(400):
    tgts = set(rng.choice(G.number_of_nodes(), rng.integers(1, 4), replace=False))
    true_hit = len(tgts & neigh) > 0
    # network proximity score: mean shortest-path from drug targets to module
    d = np.mean([min(nx.shortest_path_length(G, t, m) for m in module) for t in tgts])
    drugs.append({"prox": d, "hit": true_hit})

drugs.sort(key=lambda x: x["prox"])                    # rank by network proximity
base_rate = np.mean([d["hit"] for d in drugs])
top20 = drugs[:20]
repurpose_rate = np.mean([d["hit"] for d in top20])
print(f"   Random screen hit rate      {base_rate:.0%}")
print(f"   Network-repurposing top-20  {repurpose_rate:.0%}")
print(f"   Enrichment                  {repurpose_rate/base_rate:.1f}x")
