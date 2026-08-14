# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 16: Real-World Evidence and Clinical Integration
# Section: 16.4 Network Approaches to Clinical Trial Design > 16.4.3 Modeling a Network Meta-Analysis
# Source file: chapter_16_section_4_network_clinical_trial_design.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

treatments = ["Placebo", "DrugA", "DrugB", "DrugC", "DrugD"]

# Each trial: (treatment_j, treatment_i, observed log-OR = effect_j - effect_i, weight = 1/variance)
# DrugD is NEVER compared to Placebo directly -- only via DrugB and DrugC (indirect evidence).
trials = [
    ("DrugA", "Placebo", 0.55, 20), ("DrugB", "Placebo", 0.30, 25),
    ("DrugC", "Placebo", 0.75, 15), ("DrugA", "DrugB",   0.20, 18),
    ("DrugC", "DrugA",   0.18, 12), ("DrugD", "DrugB",   0.40, 16),
    ("DrugD", "DrugC",  -0.05, 10),
]

free = treatments[1:]                              # estimate effects vs Placebo (fixed at 0)
fi = {t: k for k, t in enumerate(free)}
X = np.zeros((len(trials), len(free))); y = np.zeros(len(trials)); w = np.zeros(len(trials))
for r, (j, i, yr, wr) in enumerate(trials):
    if j in fi: X[r, fi[j]] += 1
    if i in fi: X[r, fi[i]] -= 1
    y[r], w[r] = yr, wr

d = np.linalg.solve(X.T @ np.diag(w) @ X, X.T @ np.diag(w) @ y)   # graph-Laplacian solution
eff = {"Placebo": 0.0, **{t: d[fi[t]] for t in free}}
print("Effect vs Placebo (log-OR; higher = more effective):")
for t in sorted(eff, key=eff.get, reverse=True):
    note = "  <- from INDIRECT evidence only" if t == "DrugD" else ""
    print(f"  {t:8} {eff[t]:+.3f}{note}")
print("Ranking:", sorted(eff, key=eff.get, reverse=True))
