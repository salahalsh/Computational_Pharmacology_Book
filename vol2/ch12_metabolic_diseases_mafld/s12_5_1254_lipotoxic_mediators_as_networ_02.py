# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.4 Lipotoxic Mediators as Network Hubs: Ceramides, DAG, and Saturated Lipids
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

import matplotlib.pyplot as plt

def volcano_by_class(dl, annotation, q_cut=0.05, fc_cut=0.585):  # fc_cut ~ 1.5x
    dl = dl.join(annotation["class"])
    fig, ax = plt.subplots(figsize=(7, 6))
    for cls, sub in dl.groupby("class"):
        ax.scatter(sub["log2FC"], -np.log10(sub["q"] + 1e-300),
                   s=14, alpha=0.7, label=cls)
    ax.axhline(-np.log10(q_cut), ls="--", c="grey", lw=1)
    ax.axvline( fc_cut, ls="--", c="grey", lw=1)
    ax.axvline(-fc_cut, ls="--", c="grey", lw=1)
    ax.set_xlabel("log2 fold-change (MASH / Healthy)")
    ax.set_ylabel("-log10 FDR q-value")
    ax.set_title("Differential hepatic lipidome by class")
    ax.legend(fontsize=7, ncol=2, frameon=False)
    fig.tight_layout()
    return fig

fig = volcano_by_class(dl, annotation)
fig.savefig("figures/lipidome_volcano.png", dpi=300)
