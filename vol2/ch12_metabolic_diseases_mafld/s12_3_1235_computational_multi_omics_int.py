# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.3 Multi-Omics Integration in MAFLD Research > 12.3.5 Computational Multi-Omics Integration in Practice
# Source file: chapter_12_section_3_multi_omics_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from sklearn.cluster import SpectralClustering

def simulate_patient_multiomics(n=150, seed=3):
    """Three latent subtypes with layer-specific signals (echoing Ding et al.):
    S1 low-steatosis, S2 inflammatory/cirrhosis-risk, S3 HCC-risk."""
    rng = np.random.default_rng(seed)
    sub = rng.choice([0,1,2], size=n, p=[0.4,0.35,0.25])
    def layer(dim, effect):
        X = rng.normal(0,1,(n,dim))
        for k in range(3):
            X[sub==k, :effect] += (k+1)*1.2       # subtype-specific shift
        return pd.DataFrame(X, index=[f"P{i:03d}" for i in range(n)])
    genomics       = layer(20, 4)    # PRS-like variants
    transcriptomics= layer(200, 30)  # inflammatory / oncogenic programs
    metabolomics   = layer(80, 12)   # BCAAs, lipids, bile acids
    return {"genomics":genomics, "transcriptomics":transcriptomics,
            "metabolomics":metabolomics}, pd.Series(sub, index=genomics.index)

def affinity_matrix(X, k=20, mu=0.5):
    """Scaled-exponential patient similarity with local (kNN) bandwidth (SNF style)."""
    D = cdist(X.values, X.values, metric="euclidean")
    knn_mean = np.sort(D, axis=1)[:, 1:k+1].mean(axis=1)
    eps = (knn_mean[:,None] + knn_mean[None,:] + D) / 3 + 1e-9
    W = np.exp(-(D**2) / (mu * eps**2))
    np.fill_diagonal(W, 1.0)
    return W

def snf(matrices, k=20, iters=20):
    """Similarity Network Fusion (Wang et al. 2014), simplified."""
    Ws = [affinity_matrix(X, k) for X in matrices]
    # Row-normalized full and kNN-sparsified transition matrices
    P = [W / W.sum(axis=1, keepdims=True) for W in Ws]
    def knn_kernel(W):
        S = np.zeros_like(W)
        idx = np.argsort(-W, axis=1)[:, :k]
        for i in range(W.shape[0]):
            S[i, idx[i]] = W[i, idx[i]]
        return S / S.sum(axis=1, keepdims=True)
    S = [knn_kernel(W) for W in Ws]
    m = len(P)
    n = Ws[0].shape[0]
    for _ in range(iters):
        P_new = []
        for i in range(m):
            others = sum(P[j] for j in range(m) if j != i) / (m - 1)
            Pn = S[i] @ others @ S[i].T
            # Wang 2014 restores self-similarity and renormalises on EVERY
            # iteration. Without these two lines the status matrices diffuse
            # toward uniform: after 20 iterations the fused matrix spanned
            # max/min = 1.0019, so spectral clustering was partitioning noise
            # and scored ARI 0.48, BELOW transcriptomics alone (0.74) and far
            # below naive concatenation (0.94), directly under prose claiming
            # fusion recovers what no single layer resolves.
            Pn = Pn + np.eye(n)
            Pn = Pn / Pn.sum(axis=1, keepdims=True)
            P_new.append(Pn)
        P = [0.5*(Pn + Pn.T) for Pn in P_new]     # symmetrize
    return sum(P) / m

data, true_sub = simulate_patient_multiomics()
fused = snf([data["genomics"], data["transcriptomics"], data["metabolomics"]])

labels = SpectralClustering(n_clusters=3, affinity="precomputed",
                            random_state=0).fit_predict(fused)

# Agreement with the latent subtypes (adjusted Rand index)
from sklearn.metrics import adjusted_rand_score
print(f"Recovered subtypes vs latent truth: ARI = "
      f"{adjusted_rand_score(true_sub, labels):.2f}")
print("Subtype sizes:", pd.Series(labels).value_counts().to_dict())
