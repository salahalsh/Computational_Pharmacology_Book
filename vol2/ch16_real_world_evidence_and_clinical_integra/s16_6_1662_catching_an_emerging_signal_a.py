# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 16: Real-World Evidence and Clinical Integration
# Section: 16.6 Case Study: Post-Market Surveillance Using Network Analysis > 16.6.2 Catching an Emerging Signal, and a Hidden Syndrome
# Source file: chapter_16_section_6_case_study_post_market_surveillance.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import networkx as nx

# PART A: does a myocarditis signal emerge as spontaneous reports accrue quarter by quarter?
rng = np.random.default_rng(3)
xic_myo = xic_tot = oth_myo = oth_tot = 0; signal_q = None
print("Cumulative ROR for ICI-X -> myocarditis, by quarter:")
for q in range(1, 9):
    xic_myo += rng.binomial(80, 0.022); xic_tot += 80          # ICI-X: elevated myocarditis
    oth_myo += rng.binomial(2500, 0.007); oth_tot += 2500      # all other drugs: background
    if xic_myo == 0:
        print(f"  Q{q}: 0 cases"); continue
    a, b, c, d = xic_myo, xic_tot - xic_myo, oth_myo, oth_tot - oth_myo
    ror = (a * d) / (b * c)
    lo = np.exp(np.log(ror) - 1.96 * np.sqrt(1/a + 1/b + 1/c + 1/d))
    if lo > 1 and signal_q is None: signal_q = q
    print(f"  Q{q}: cases={a:2d}  ROR={ror:5.2f}  ROR_lo={lo:4.2f}  {'** SIGNAL' if lo > 1 else '(not yet)'}")
print(f"Signal first credible at Q{signal_q}: too few cases earlier to be sure.\n")

# PART B: do the drug's adverse events co-report as one syndrome? (co-occurrence network)
rng2 = np.random.default_rng(21)
events = ["Myocarditis", "Myositis", "MyastheniaGravis", "Fatigue", "Rash", "Colitis"]
ei = {e: i for i, e in enumerate(events)}; n = 800
R = np.zeros((n, len(events)), int)
triad = rng2.random(n) < 0.05                                   # 5% carry the true overlap syndrome
for e, p in [("Fatigue", .25), ("Rash", .15), ("Colitis", .12)]:
    R[:, ei[e]] = (rng2.random(n) < p).astype(int)
for e in ["Myocarditis", "Myositis", "MyastheniaGravis"]:
    R[:, ei[e]] = (rng2.random(n) < np.where(triad, 0.85, 0.01)).astype(int)

C = R.sum(0); G = nx.Graph(); G.add_nodes_from(events)
for i in range(len(events)):
    for j in range(i + 1, len(events)):
        Cij = int((R[:, i] & R[:, j]).sum())
        if Cij and Cij * n / (C[i] * C[j]) > 3:                # strong co-reporting
            G.add_edge(events[i], events[j], rr=round(Cij * n / (C[i] * C[j]), 1))
modules = [sorted(c) for c in nx.community.greedy_modularity_communities(G) if len(c) >= 2]
print("Adverse-event co-reporting network among ICI-X reports:")
for u, v, w in sorted(G.edges(data="rr"), key=lambda e: -e[2]):
    print(f"  {u} - {v}  (co-report RR={w})")
print("Detected syndrome module:", modules)
