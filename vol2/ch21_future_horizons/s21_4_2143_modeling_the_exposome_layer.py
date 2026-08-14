# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 21: Future Horizons
# Section: 21.4 The Exposome and Environmental Networks > 21.4.3 Modeling the Exposome Layer
# Source file: chapter_21_section_4_exposome_environmental_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score
rng = np.random.default_rng(4)

# Disease risk is driven mostly by GENE x ENVIRONMENT interactions:
# a variant is harmful only when a matching exposure is present. The genome
# alone cannot see this -- the same variant is benign without the exposure.
N, n_gene, n_env = 4000, 30, 15
G = (rng.random((N, n_gene)) < 0.25).astype(float)     # variants present
E = (rng.random((N, n_env))  < 0.35).astype(float)     # exposures present

gene_w = rng.random(n_gene) * 0.2                       # weak main genetic effect
gxe_w  = rng.random((n_gene, n_env)) * 2.0              # strong interaction effect
gxe_w *= (rng.random((n_gene, n_env)) < 0.06)          # but sparse: few real pairs

risk = G @ gene_w + np.einsum('ig,ie,ge->i', G, E, gxe_w)
disease = (risk > np.quantile(risk, 0.70)).astype(int)

X_gene = G
GxE = (G[:, :, None] * E[:, None, :]).reshape(N, -1)
X_full = np.hstack([G, E, GxE])

for name, X in [("Genome-only network", X_gene), ("Genome + exposome network", X_full)]:
    auc = cross_val_score(LogisticRegression(max_iter=3000, C=1.0),
                          X, disease, cv=5, scoring="roc_auc").mean()
    print(f"   {name:30s} predicts disease at AUC {auc:.2f}")
