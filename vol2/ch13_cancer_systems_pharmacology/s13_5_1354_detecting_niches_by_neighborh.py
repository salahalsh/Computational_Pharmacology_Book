# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 13: Cancer Systems Pharmacology
# Section: 13.5 Single-Cell and Spatial Networks in Cancer > 13.5.4 Detecting Niches by Neighborhood Enrichment
# Source file: chapter_13_section_5_singlecell_spatial_networks_cancer.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

def neighborhood_enrichment(coords, labels, k=10, perms=200, seed=1):
    """Spatial co-location z-scores between cell types (permutation null).
    coords: (n,2) array; labels: length-n array of cell-type strings."""
    rng = np.random.default_rng(seed)
    types = sorted(set(labels)); idx = {t: i for i, t in enumerate(types)}
    tree = cKDTree(coords)
    _, nn = tree.query(coords, k=k+1)          # k neighbors (+ self at col 0)

    def counts(lab):
        C = np.zeros((len(types), len(types)))
        for i, ti in enumerate(lab):
            for j in nn[i, 1:]:
                C[idx[ti], idx[lab[j]]] += 1
        return C

    observed = counts(labels)
    null = np.stack([counts(rng.permutation(labels)) for _ in range(perms)])
    z = (observed - null.mean(0)) / (null.std(0) + 1e-9)
    return pd.DataFrame(z, index=types, columns=types).round(1)

# Synthetic tissue: CSC and TAM form a niche; CD8 T cells are excluded from it
rng = np.random.default_rng(0)
def blob(n, cx, cy, s): return np.c_[rng.normal(cx, s, n), rng.normal(cy, s, n)]
coords = np.vstack([blob(120, 3, 3, 0.8), blob(120, 3.2, 3.1, 0.8),
                    blob(150, 7, 7, 1.5), blob(150, 5, 5, 2.5)])
labels = np.array(["CSC"]*120 + ["TAM"]*120 + ["CD8T"]*150 + ["Cancer"]*150)

Z = neighborhood_enrichment(coords, labels)
print("Neighborhood enrichment z-scores (row cell near column cell):")
print(Z.to_string())
print(f"\nCSC-TAM co-location z = {Z.loc['CSC','TAM']}  (niche)")
print(f"CSC-CD8T co-location z = {Z.loc['CSC','CD8T']}  (exclusion)")
