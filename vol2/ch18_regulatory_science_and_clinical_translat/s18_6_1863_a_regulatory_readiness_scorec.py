# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 18: Regulatory Science and Clinical Translation
# Section: 18.6 Case Study: Regulatory Translation of a Network-Derived Therapy > 18.6.3 A Regulatory-Readiness Scorecard
# Source file: chapter_18_section_6_case_study_regulatory_translation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

requirements = {
    "Drug (IND->NDA, 18.1)":        ["safety established", "efficacy in enriched trial", "CMC/quality"],
    "Companion Dx (18.3/18.5)":     ["analytical validity", "clinical validity", "clinical utility"],
    "QSP model / MIDD (18.2)":      ["context of use", "verification", "validation vs data", "uncertainty quantified"],
    "AI response tool (SaMD, 18.4)":["use & risk classified", "GMLP followed", "change-control plan", "monitoring plan"],
}

def readiness(program):
    comp = {c: np.mean(v) for c, v in program.items()}
    return comp, np.mean(list(comp.values())), min(comp, key=lambda c: np.mean(program[c]))

early = {"Drug (IND->NDA, 18.1)": [True, False, False],
         "Companion Dx (18.3/18.5)": [True, True, False],
         "QSP model / MIDD (18.2)": [True, True, False, False],
         "AI response tool (SaMD, 18.4)": [True, False, False, False]}
ready = {"Drug (IND->NDA, 18.1)": [True, True, True],
         "Companion Dx (18.3/18.5)": [True, True, True],
         "QSP model / MIDD (18.2)": [True, True, True, True],
         "AI response tool (SaMD, 18.4)": [True, True, True, False]}   # monitoring plan pending

for name, prog in [("Early program", early), ("Submission-ready program", ready)]:
    comp, overall, gating = readiness(prog)
    print(f"\n{name}: overall readiness {overall:.0%}   gating track = {gating} ({comp[gating]:.0%})")
    for c, s in comp.items():
        print(f"   {c:32s} {s:4.0%}  {'#'*int(round(s*10))}")
