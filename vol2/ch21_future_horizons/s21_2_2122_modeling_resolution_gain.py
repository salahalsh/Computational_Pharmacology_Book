# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 21: Future Horizons
# Section: 21.2 Single-Cell and Spatial Multi-Omics at Scale > 21.2.2 Modeling Resolution Gain
# Source file: chapter_21_section_2_single_cell_spatial_omics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
rng = np.random.default_rng(3)

n_edges = 400
edges = [{
    "needs_singlecell": rng.random() < 0.7,     # most interactions are cell-type-specific
    "needs_spatial":    rng.random() < 0.5,      # half require knowing which cells are adjacent
    "modality":         rng.choice(["rna", "protein", "metabolite"], p=[0.5, 0.3, 0.2]),
} for _ in range(n_edges)]

technologies = {
    "Bulk transcriptomics":    {"singlecell": False, "spatial": False, "modalities": {"rna"}},
    "Single-cell RNA-seq":     {"singlecell": True,  "spatial": False, "modalities": {"rna"}},
    "Spatial transcriptomics": {"singlecell": True,  "spatial": True,  "modalities": {"rna"}},
    "Spatial multi-omics":     {"singlecell": True,  "spatial": True,  "modalities": {"rna","protein","metabolite"}},
}
def recovered(tech):
    return sum((not e["needs_singlecell"] or tech["singlecell"]) and
               (not e["needs_spatial"]    or tech["spatial"]) and
               (e["modality"] in tech["modalities"]) for e in edges)

for name, tech in technologies.items():
    print(f"   {name:26s} {recovered(tech)/n_edges:.0%} of the true network recovered")
