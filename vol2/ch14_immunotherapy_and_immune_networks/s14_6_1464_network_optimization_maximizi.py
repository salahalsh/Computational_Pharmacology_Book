# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 14: Immunotherapy and Immune Networks
# Section: 14.6 Integrated Case Study: Optimizing Checkpoint Combinations > 14.6.4 Network Optimization: Maximizing Net Benefit
# Source file: chapter_14_section_6_case_study_checkpoint_combination.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Each regimen: efficacy (T-cell reactivation, section 14.1) and a toxicity weight.
regimens = {
    "anti-PD-1":      {"efficacy": 0.55, "tox": 1.0},   # gentle, modest efficacy
    "PD-1 + CTLA-4":  {"efficacy": 0.88, "tox": 4.0},   # highest efficacy, highest toxicity
    "PD-1 + LAG-3":   {"efficacy": 0.78, "tox": 2.0},   # near-equal efficacy, gentler
}

def net_benefit(regimen, patient_risk, lam=0.03):
    """Net benefit = efficacy - lambda * toxicity_weight * patient irAE risk."""
    r = regimens[regimen]
    return r["efficacy"] - lam * r["tox"] * patient_risk

for label, risk in [("Low irAE risk (risk = 1.0)", 1.0),
                    ("High irAE risk (risk = 3.0)", 3.0)]:
    scores = {reg: net_benefit(reg, risk) for reg in regimens}
    best = max(scores, key=scores.get)
    print(f"{label}:")
    for reg, s in scores.items():
        print(f"   {reg:16s} net benefit = {s:+.3f}")
    print(f"   -> optimal regimen: {best}\n")
