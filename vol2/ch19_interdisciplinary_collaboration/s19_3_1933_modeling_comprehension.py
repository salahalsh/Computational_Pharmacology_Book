# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 19: Interdisciplinary Collaboration
# Section: 19.3 Communication Across Disciplines > 19.3.3 Modeling Comprehension
# Source file: chapter_19_section_3_communication_across_disciplines.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

# A network-pharmacology finding communicated from a computational biologist to a clinician
concepts = {
    "disease module":      "jargon", "hazard ratio":    "shared",
    "edge betweenness":    "jargon", "adverse event":   "shared",
    "network propagation": "jargon", "dose":            "shared",
    "false discovery rate":"jargon", "biomarker":       "shared",
}
P_SHARED, P_JARGON, P_DEFINED = 0.95, 0.40, 0.90    # prob. the receiver understands correctly

def comprehension(use_glossary):
    ps = [P_SHARED if kind == "shared" else (P_DEFINED if use_glossary else P_JARGON)
          for kind in concepts.values()]
    return np.mean(ps)

njargon = sum(k == "jargon" for k in concepts.values())
print(f"Message: {len(concepts)} concepts ({njargon} discipline-specific jargon terms)")
print(f"Comprehension without a shared glossary: {comprehension(False):.0%}")
print(f"Comprehension with a shared glossary:    {comprehension(True):.0%}")
