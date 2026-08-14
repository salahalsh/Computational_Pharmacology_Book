# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 15: Precision Medicine and Patient-Specific Networks
# Section: 15.2 Pharmacogenomics and Network Integration > 15.2.3 From Genotype to Dose
# Source file: chapter_15_section_2_pharmacogenomics_network_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# CYP2D6 star-allele activity values (CPIC activity-score system)
allele_activity = {"*1": 1.0, "*2": 1.0, "*4": 0.0, "*5": 0.0,
                   "*10": 0.25, "*17": 0.5, "*1xN": 2.0}   # *1xN = gene duplication

def phenotype(diplotype):
    score = sum(allele_activity[a] for a in diplotype)
    if score == 0:      ph = "Poor metabolizer"
    elif score <= 1.0:  ph = "Intermediate metabolizer"
    elif score <= 2.25: ph = "Normal metabolizer"
    else:               ph = "Ultrarapid metabolizer"
    return score, ph

def recommend(diplotype, prodrug=True):
    """prodrug=True: drug is activated by CYP2D6 (e.g., codeine -> morphine)."""
    score, ph = phenotype(diplotype)
    prodrug_action = {
        "Poor metabolizer":         "Avoid: no active drug formed (no analgesia)",
        "Intermediate metabolizer": "Use with caution; monitor efficacy",
        "Normal metabolizer":       "Standard dose",
        "Ultrarapid metabolizer":   "Avoid: toxic active-metabolite excess",
    }
    return score, ph, prodrug_action[ph]

patients = {"P1": ["*1", "*1"], "P2": ["*4", "*4"],
            "P3": ["*1", "*10"], "P4": ["*1xN", "*1"]}
print("Codeine (prodrug activated by CYP2D6):")
for p, dip in patients.items():
    score, ph, rec = recommend(dip, prodrug=True)
    print(f"  {p} {'/'.join(dip):9s} score={score:.2f}  {ph:26s} -> {rec}")
