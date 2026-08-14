# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 19: Interdisciplinary Collaboration
# Section: 19.4 Industry-Academia Partnerships > 19.4.2 Modeling Partnership Value
# Source file: chapter_19_section_4_industry_academia_partnerships.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

phases = ["discovery", "development"]
skill = {                                   # P(phase succeeds | who leads it)
    "Academia only": {"discovery": 0.80, "development": 0.30},
    "Industry only": {"discovery": 0.40, "development": 0.85},
    "Partnership":   {"discovery": 0.80, "development": 0.85},   # each leads its strength
}

for actor, p in skill.items():
    e2e = np.prod([p[ph] for ph in phases])
    print(f"{actor:14s} -> end-to-end success = {e2e:.2f}")

best_solo = max(np.prod([skill[a][ph] for ph in phases]) for a in ["Academia only", "Industry only"])
partner   = np.prod([skill["Partnership"][ph] for ph in phases])
print(f"\nPartnership {partner:.2f} vs best solo {best_solo:.2f} = {partner/best_solo:.1f}x")

# Governance risk: IP and publication disputes erode the partnership's value if unmanaged
for friction, label in [(0.0, "well-governed"), (0.35, "poor governance (IP/publication disputes)")]:
    print(f"   Partnership, {label}: effective success = {partner*(1-friction):.2f}")
