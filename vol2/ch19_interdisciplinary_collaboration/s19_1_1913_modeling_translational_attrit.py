# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 19: Interdisciplinary Collaboration
# Section: 19.1 Bridging Computational Biologists and Clinicians > 19.1.3 Modeling Translational Attrition
# Source file: chapter_19_section_1_bridging_computational_clinical.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

# Translation from computational discovery to clinical practice is a chain of disciplinary handoffs.
handoffs = ["comp-bio -> translational", "translational -> preclinical",
            "preclinical -> clinical", "clinical -> practice"]

def end_to_end(p_handoff):
    """Probability a discovery survives ALL handoffs (multiplicative attrition)."""
    return np.prod([p_handoff] * len(handoffs))

p_siloed  = 0.60      # weak cross-disciplinary communication / misaligned mental models
p_bridged = 0.85      # a bridging translational role improves each handoff

s, b = end_to_end(p_siloed), end_to_end(p_bridged)
print(f"{len(handoffs)} handoffs from discovery to clinic")
print(f"Siloed teams  (per-handoff {p_siloed:.0%}): end-to-end translation = {s:.0%}")
print(f"Bridged teams (per-handoff {p_bridged:.0%}): end-to-end translation = {b:.0%}")
print(f"A bridging role raises end-to-end success {b/s:.1f}x ({s:.0%} -> {b:.0%}).")
