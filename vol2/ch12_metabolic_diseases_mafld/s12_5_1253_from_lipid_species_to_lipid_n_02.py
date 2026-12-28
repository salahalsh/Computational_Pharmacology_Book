# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.3 From Lipid Species to Lipid Networks: Reconstruction Methods
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

from numpy.linalg import svd

def eigenlipids(lipidome, modules):
    """First PC of each module's species as a module summary (eigenlipid)."""
    eig = {}
    for name, members in modules.items():
        members = [m for m in members if m in lipidome.columns]
        if len(members) < 3:
            continue
        X = lipidome[members]
        X = (X - X.mean()) / X.std(ddof=0)      # standardize species
        U, S, Vt = svd(X.values, full_matrices=False)
        pc1 = U[:, 0] * S[0]
        # Orient so higher eigenlipid = higher mean module abundance
        if np.corrcoef(pc1, X.mean(axis=1))[0, 1] < 0:
            pc1 = -pc1
        eig[name] = pd.Series(pc1, index=lipidome.index)
    return pd.DataFrame(eig)

from scipy.stats import spearmanr

eig_df = eigenlipids(lipidome, modules)
stage = metadata.loc[eig_df.index, "fibrosis_stage"].astype(float)
print("\nModule-fibrosis associations (Spearman):")
for mod in eig_df.columns:
    rho, p = spearmanr(eig_df[mod], stage)
    flag = " *" if p < 0.05 else ""
    print(f"  {mod}: rho={rho:+.2f}, p={p:.3g}{flag}")
