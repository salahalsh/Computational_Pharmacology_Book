# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 13: Cancer Systems Pharmacology
# Section: 13.4 The Tumor Microenvironment as a Network > 13.4.5 Building a Cell-Cell Communication Network
# Source file: chapter_13_section_4_tumor_microenvironment_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# The expression values below are stylized, not measured. Each non-default
# value is traceable to a cited marker programme; the comments name the source.
# No random numbers are used anywhere in this listing, so the printed output
# is fully deterministic and identical on every run.

import pandas as pd

cells = ["Cancer", "iCAF", "mCAF", "TAM_SPP1", "CD8T", "Endothelial"]
genes = ["VEGFA","FLT1","SPP1","CD44","CXCL12","CXCR4",
         "TGFB1","TGFBR1","C3","C3AR1","IL6","IL6R"]

# Mean expression per cell type (rows = cells, cols = genes); stylized values.
E = pd.DataFrame(0.2, index=cells, columns=genes)
# mCAF: angiogenic and matrix programme (VEGFA, CXCL12, TGFB1). C3 sits here,
# not on the iCAF: in gastric-cancer peritoneal metastases the THBS2+ matrix
# CAF is the complement C3 source that recruits and reprograms macrophages
# into SPP1+ TAMs through C3AR1 (Li Y et al., Gut 2025;74(3):350-363,
# doi:10.1136/gutjnl-2024-333617).
E.loc["mCAF",        ["VEGFA","CXCL12","TGFB1","C3"]] = [3, 3, 2, 2]
# iCAF: inflammatory cytokine programme (IL-6, CXCL12); no complement output
# (Ma C et al., Mol Cancer 2023;22(1):170, doi:10.1186/s12943-023-01876-x).
E.loc["iCAF",        ["IL6","CXCL12"]]      = [3, 2]
# TAM_SPP1: SPP1-high macrophage, C3AR1-bearing receiver of the mCAF C3 signal
# (Li Y et al., Gut 2025); also an autocrine/paracrine C3 and IL-6 source.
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
# Rank the directed edges themselves. The diagonal is zero by construction, so
# drop it before ranking.
edges = M.stack()
edges = edges[edges > 0].sort_values(ascending=False)

print("\nStrongest channels (sender -> receiver):")
for (s, r), score in edges.head(8).items():
    print(f"  {s:12s} -> {r:12s} {score:6.2f}")

top = edges.index[0]
print(f"\nStrongest channel: {top[0]} -> {top[1]} (score {edges.iloc[0]:.1f})")

# The stroma-myeloid edge the section targets therapeutically.
print(f"\nStroma-myeloid niche edge mCAF -> TAM_SPP1: {M.loc['mCAF', 'TAM_SPP1']:.2f}")
print(f"  of which C3 -> C3AR1 contributes: "
      f"{E.loc['mCAF', 'C3'] * E.loc['TAM_SPP1', 'C3AR1']:.2f}")
