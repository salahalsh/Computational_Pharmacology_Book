# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 13: Cancer Systems Pharmacology
# Section: 13.4 The Tumor Microenvironment as a Network > 13.4.5 Building a Cell-Cell Communication Network
# Source file: chapter_13_section_4_tumor_microenvironment_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

cells = ["Cancer", "iCAF", "mCAF", "TAM_SPP1", "CD8T", "Endothelial"]
genes = ["VEGFA","FLT1","SPP1","CD44","CXCL12","CXCR4",
         "TGFB1","TGFBR1","C3","C3AR1","IL6","IL6R"]

# Mean expression per cell type (rows = cells, cols = genes); stylized values.
E = pd.DataFrame(0.2, index=cells, columns=genes)
E.loc["mCAF",        ["VEGFA","CXCL12","TGFB1"]] = [3, 3, 2]
E.loc["iCAF",        ["IL6","CXCL12","C3"]]      = [3, 2, 2]
E.loc["TAM_SPP1",    ["SPP1","C3","IL6","C3AR1","CD44"]] = [3, 2, 2, 2, 2]
E.loc["Cancer",      ["VEGFA","CD44","CXCR4","FLT1"]]    = [2, 3, 2, 0.5]
E.loc["Endothelial", ["FLT1"]]  = [3]
E.loc["CD8T",        ["TGFBR1","CXCR4","IL6R","C3AR1"]]  = [2, 2, 2, 1]

# Ligand -> receptor pairs (a curated database in practice)
LR = [("VEGFA","FLT1"), ("SPP1","CD44"), ("CXCL12","CXCR4"),
      ("TGFB1","TGFBR1"), ("C3","C3AR1"), ("IL6","IL6R")]

def communication_network(E, LR):
    """Directed cell-cell communication scores (sender -> receiver)."""
    M = pd.DataFrame(0.0, index=E.index, columns=E.index)
    for s in E.index:
        for r in E.index:
            if s == r:
                continue
            M.loc[s, r] = sum(E.loc[s, lig] * E.loc[r, rec] for lig, rec in LR)
    return M

M = communication_network(E, LR)
senders   = M.sum(axis=1).sort_values(ascending=False)   # out-strength
receivers = M.sum(axis=0).sort_values(ascending=False)   # in-strength

print("Signaling hubs (out-strength):")
print(senders.round(1).to_string())
print("\nMost-instructed cells (in-strength):")
print(receivers.round(1).to_string())
top = M.stack().idxmax()
print(f"\nStrongest channel: {top[0]} -> {top[1]} (score {M.stack().max():.1f})")
