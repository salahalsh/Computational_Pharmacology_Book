# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 15: Precision Medicine and Patient-Specific Networks
# Section: 15.5 Applications in Neurodegenerative and Autoimmune Diseases > 15.5.4 Shared Modules and Network-Based Repurposing
# Source file: chapter_15_section_5_neurodegenerative_autoimmune_applications.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import networkx as nx

# Model interactome: two loosely connected regions (neuro | autoimmune)
gN = nx.barabasi_albert_graph(200, 2, seed=1)
gA = nx.barabasi_albert_graph(200, 2, seed=2)
G = nx.disjoint_union(gN, gA)                       # P0-P199 neuro, P200-P399 autoimmune
rng = np.random.default_rng(5)
for _ in range(5):                                  # a few inter-region bridges
    G.add_edge(int(rng.integers(0, 200)), int(rng.integers(200, 400)))
G = nx.relabel_nodes(G, {i: f"P{i}" for i in G.nodes()})

# Disease modules = a shared core + disease-specific genes bound to that core.
# AD & PD share a neuroinflammation core; RA & SLE share a cytokine core.
core = {"AD": ["P30","P31","P32","P33","P34"], "PD": ["P30","P31","P32","P33","P34"],
        "RA": ["P230","P231","P232","P233","P234"], "SLE": ["P230","P231","P232","P233","P234"]}
specific = {"AD":["AD1","AD2","AD3"], "PD":["PD1","PD2","PD3"],
            "RA":["RA1","RA2","RA3"], "SLE":["SLE1","SLE2","SLE3"]}
for d in core:                                      # specific genes interact with the core
    for j, g in enumerate(specific[d]):
        G.add_edge(g, core[d][j])
disease_genes = {d: set(core[d]) | set(specific[d]) for d in core}

# Menche et al. network separation S_AB
sp = dict(nx.all_pairs_shortest_path_length(G))
def mean_min(A, B):
    ds = [min([sp[a][b] for b in B if b in sp[a] and a != b], default=np.nan) for a in A]
    return np.mean([d for d in ds if d == d])
d_within = lambda A: mean_min(list(A), list(A))
def separation(A, B):
    return (mean_min(A, B) + mean_min(B, A)) / 2 - (d_within(A) + d_within(B)) / 2

dis = list(disease_genes)
S = {(a, b): separation(disease_genes[a], disease_genes[b]) for a in dis for b in dis if a < b}
cut = (min(S.values()) + max(S.values())) / 2        # cluster diseases by separation
print("Repurposing candidates (small separation -> shared module):")
for (a, b), s in sorted(S.items(), key=lambda kv: kv[1]):
    if s < cut:
        print(f"  {a} <-> {b}: S={s:+.2f}  shared module -> a drug for one is a candidate for the other")
