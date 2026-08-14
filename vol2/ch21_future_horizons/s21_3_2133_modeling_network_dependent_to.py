# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 21: Future Horizons
# Section: 21.3 Organoids and Organ-on-Chip Networks > 21.3.3 Modeling Network-Dependent Toxicity
# Source file: chapter_21_section_3_organoids_organ_on_chip.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
rng = np.random.default_rng(5)

cell_parts = ["hepatocyte", "kupffer", "stellate", "endothelial", "cardiomyocyte", "kidney"]
toxicities = [set(rng.choice(cell_parts, size=rng.integers(1, 4), replace=False))
              for _ in range(300)]                      # each needs 1-3 interacting parts

systems = {
    "2D monoculture":            {"hepatocyte"},
    "Liver organoid (spheroid)": {"hepatocyte", "kupffer", "stellate", "endothelial"},
    "Multi-organ-on-chip":       set(cell_parts),
}
for name, parts in systems.items():
    d = sum(tox <= parts for tox in toxicities)         # detects if it contains all required parts
    print(f"   {name:28s} detects {d/len(toxicities):.0%} of network-dependent toxicities")
