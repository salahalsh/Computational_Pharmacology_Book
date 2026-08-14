# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 17: Ethical and Technical Challenges
# Section: 17.6 Case Study: Building a Trustworthy Network-Pharmacology Pipeline > 17.6.3 A Trustworthiness Scorecard
# Source file: chapter_17_section_6_case_study_trustworthy_network_pharmacology.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

checklist = {
    "Privacy (17.1)":          ["de-identified/k-anonymous", "federated or DP", "governance & consent"],
    "Reproducibility (17.2)":  ["code+data shared", "env pinned/containerized", "leakage-free validation"],
    "Fairness (17.3)":         ["subgroups reported", "representative data", "bias mitigated"],
    "Interpretability (17.4)": ["explanation available", "explanation validated", "mechanism traceable"],
    "Standardization (17.5)":  ["standard vocabularies", "common data model", "FAIR & open"],
}

def score(pipeline):
    """pipeline: dimension -> list of booleans (item met?). Returns per-dim, overall, weakest link."""
    dim = {d: np.mean(v) for d, v in pipeline.items()}
    overall = np.mean(list(dim.values()))
    return dim, overall, min(dim, key=dim.get)          # deployment gated by the weakest dimension

naive = {"Privacy (17.1)": [True, False, False], "Reproducibility (17.2)": [False, False, False],
         "Fairness (17.3)": [False, False, False], "Interpretability (17.4)": [True, False, False],
         "Standardization (17.5)": [True, False, False]}
trustworthy = {"Privacy (17.1)": [True, True, True], "Reproducibility (17.2)": [True, True, True],
               "Fairness (17.3)": [True, True, False], "Interpretability (17.4)": [True, True, True],
               "Standardization (17.5)": [True, True, True]}

for name, p in [("Naive pipeline", naive), ("Trustworthy pipeline", trustworthy)]:
    dim, overall, weakest = score(p)
    print(f"\n{name}: overall trust = {overall:.0%}   weakest link = {weakest} ({dim[weakest]:.0%})")
    for d, s in dim.items():
        print(f"   {d:24s} {s:4.0%}  {'#'*int(round(s*10))}")
