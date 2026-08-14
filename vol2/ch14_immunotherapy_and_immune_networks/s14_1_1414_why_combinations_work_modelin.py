# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 14: Immunotherapy and Immune Networks
# Section: 14.1 Immune Checkpoint Networks > 14.1.4 Why Combinations Work: Modeling Checkpoint Integration
# Source file: chapter_14_section_1_immune_checkpoint_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def tcell_activation(activating=3.0, checkpoints=None, blockade=None):
    """T-cell activation = sigmoid(activating drive - sum of active inhibitory checkpoints).
    checkpoints: {name: expression level}; blockade: set of checkpoints blocked by drugs."""
    checkpoints = checkpoints or {}
    blockade = blockade or set()
    inhibition = sum(v for name, v in checkpoints.items() if name not in blockade)
    return 1.0 / (1.0 + np.exp(-(activating - inhibition)))

# An exhausted CD8 T cell co-expresses several inhibitory receptors
exhausted = {"PD1": 2.0, "CTLA4": 1.5, "LAG3": 1.5}

regimens = {
    "no therapy":               set(),
    "anti-PD-1":                {"PD1"},
    "anti-PD-1 + anti-CTLA-4":  {"PD1", "CTLA4"},
    "anti-PD-1 + anti-LAG-3":   {"PD1", "LAG3"},
    "triple blockade":          {"PD1", "CTLA4", "LAG3"},
}
for name, blockade in regimens.items():
    a = tcell_activation(checkpoints=exhausted, blockade=blockade)
    print(f"{name:26s} activation = {a:.2f}")
