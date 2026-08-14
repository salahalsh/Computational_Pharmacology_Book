# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 16: Real-World Evidence and Clinical Integration
# Section: 16.1 Networks from Electronic Health Records > 16.1.3 Building a Comorbidity Network
# Source file: chapter_16_section_1_ehr_derived_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import networkx as nx

rng = np.random.default_rng(4)
N = 5000
diseases = ["T2D","Obesity","HTN","CKD","MI",       # cardiometabolic
            "Depression","Anxiety","Insomnia",       # mental health
            "Asthma"]                                 # sporadic
idx = {d: i for i, d in enumerate(diseases)}
D = len(diseases); M = np.zeros((N, D), int)

# Latent cluster drivers create correlated diagnoses (comorbidity)
cardio = rng.random(N) < 0.30
mental = rng.random(N) < 0.25
flag = lambda mask, p_in, p_out: (rng.random(N) < np.where(mask, p_in, p_out)).astype(int)
for d, p in [("T2D",.75),("Obesity",.70),("HTN",.72),("CKD",.45),("MI",.40)]:
    M[:, idx[d]] = flag(cardio, p, 0.06)
for d, p in [("Depression",.70),("Anxiety",.68),("Insomnia",.60)]:
    M[:, idx[d]] = flag(mental, p, 0.06)
M[:, idx["Asthma"]] = (rng.random(N) < 0.08).astype(int)

# Comorbidity strength = relative risk  RR_ij = C_ij * N / (C_i * C_j)
C = M.sum(0); G = nx.Graph(); G.add_nodes_from(diseases)
for a in range(D):
    for b in range(a + 1, D):
        Cij = int((M[:, a] & M[:, b]).sum())
        if Cij and Cij * N / (C[a] * C[b]) > 1.5:     # robust co-occurrence
            G.add_edge(diseases[a], diseases[b], rr=round(Cij * N / (C[a] * C[b]), 2))

comms = list(nx.community.greedy_modularity_communities(G, weight="rr"))
deg = dict(G.degree(weight="rr")); hub = max(deg, key=deg.get)
print(f"Comorbidity network: {G.number_of_edges()} edges (RR>1.5)")
for i, c in enumerate(comms, 1):
    print(f"  Module {i}: {sorted(c)}")
print(f"Hub disease (weighted degree): {hub}")
