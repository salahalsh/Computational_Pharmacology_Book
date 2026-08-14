# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 18: Regulatory Science and Clinical Translation
# Section: 18.3 Biomarker Qualification and Clinical Utility > 18.3.3 Modeling Clinical Utility
# Source file: chapter_18_section_3_biomarker_qualification.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

rng = np.random.default_rng(2)
n = 20000
biomarker_pos = rng.random(n) < 0.35                 # 35% carry the predictive marker
base_risk, benefit_pos, benefit_neg, harm = 0.30, 0.18, 0.00, 0.04

def outcome(treat):
    """Net bad-event rate = disease events + treatment harms, given a treat mask."""
    risk = base_risk - treat * np.where(biomarker_pos, benefit_pos, benefit_neg)
    return (risk + treat * harm).mean()

# Realistic assay: sensitivity 0.90, specificity 0.85 (analytical validity is imperfect)
called_pos = np.where(biomarker_pos, rng.random(n) < 0.90, rng.random(n) < 0.15)
strategies = {
    "Treat none": np.zeros(n, bool),
    "Treat all": np.ones(n, bool),
    "Biomarker-guided (perfect test)": biomarker_pos,
    "Biomarker-guided (real assay 90/85)": called_pos,
}
for name, treat in strategies.items():
    print(f"   {name:38s} net bad-event rate = {outcome(treat):.4f}")
print(f"\nBest strategy: {min(strategies, key=lambda s: outcome(strategies[s]))}")
