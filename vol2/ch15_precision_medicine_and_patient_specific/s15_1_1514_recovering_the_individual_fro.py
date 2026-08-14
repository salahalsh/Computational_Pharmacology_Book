# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 15: Precision Medicine and Patient-Specific Networks
# Section: 15.1 From Population to Individual Networks > 15.1.4 Recovering the Individual from the Population
# Source file: chapter_15_section_1_population_to_individual_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

rng = np.random.default_rng(3)
genes = ["G1", "G2", "G3", "G4", "G5"]
n = 80
X = rng.normal(0, 1, (n, 5))
X[:40, 1] = 0.97 * X[:40, 0] + 0.15 * rng.normal(0, 1, 40)  # subgroup A: G1-G2 wired
X[40:, 2] = 0.97 * X[40:, 0] + 0.15 * rng.normal(0, 1, 40)  # subgroup B: G1-G3 wired

def corr_net(M):
    c = np.corrcoef(M.T); np.fill_diagonal(c, 0); return c

agg = corr_net(X)                                # population (aggregate) network

def lioness(i):
    """Single-sample network for patient i = n*aggregate - (n-1)*leave-one-out."""
    loo = corr_net(np.delete(X, i, axis=0))
    return n * agg - (n - 1) * loo

print(f"Population network:  G1-G2 = {agg[0,1]:.2f}   G1-G3 = {agg[0,2]:.2f}   (both look active)")
print("\nPatient-specific networks:")
for i, label in [(10, "Patient A (subgroup A)"), (50, "Patient B (subgroup B)")]:
    net = lioness(i)
    dominant = "G1-G2" if net[0,1] > net[0,2] else "G1-G3"
    print(f"  {label}: G1-G2 = {net[0,1]:+.2f}   G1-G3 = {net[0,2]:+.2f}   -> dominant: {dominant}")
