# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 18: Regulatory Science and Clinical Translation
# Section: 18.1 Regulatory Pathways for Network-Based Therapeutics > 18.1.3 Modeling the Pathway Decision
# Source file: chapter_18_section_1_regulatory_pathways.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def classify(p):
    """Map a product's attributes to its FDA regulatory pathway and key requirement."""
    if p["informs_sponsor_decision_only"]:
        return ("MIDD evidence within a drug submission (IND/NDA/BLA)",
                "model credibility for its context of use (no standalone approval)")
    if p["is_therapeutic"]:
        return ("New drug/biologic - IND -> NDA/BLA",
                "safety + substantial evidence of effectiveness (trials)")
    if p["selects_or_doses_another_drug"]:
        return ("Companion diagnostic (CDx) - co-developed with the drug",
                "analytical + clinical validation; often PMA, co-labeled with the drug")
    if p["is_software"] and p["drives_clinical_decision"]:
        return ("Software as a Medical Device (SaMD)",
                "risk-based clearance/approval; GMLP; optional predetermined "
                "change control plan")   # optional: without one, a significant
                                         # model change generally needs a new
                                         # marketing submission
    # De Novo is the route for a novel low-to-moderate-risk device with no
    # predicate, and it belongs beside the other two: Table 18.1 lists all
    # three, and this line named only 510(k) and PMA.
    return ("Device / diagnostic (510(k), De Novo, or PMA)",
            "analytical + clinical performance")

products = [
    {"name": "Multi-target small-molecule inhibitor (network-designed)", "is_therapeutic": True,
     "is_software": False, "selects_or_doses_another_drug": False,
     "drives_clinical_decision": False, "informs_sponsor_decision_only": False},
    {"name": "Network-biomarker test that selects a targeted therapy", "is_therapeutic": False,
     "is_software": True, "selects_or_doses_another_drug": True,
     "drives_clinical_decision": True, "informs_sponsor_decision_only": False},
    {"name": "AI model recommending a treatment regimen", "is_therapeutic": False,
     "is_software": True, "selects_or_doses_another_drug": False,
     "drives_clinical_decision": True, "informs_sponsor_decision_only": False},
    {"name": "QSP model used by sponsor to justify a dose", "is_therapeutic": False,
     "is_software": True, "selects_or_doses_another_drug": False,
     "drives_clinical_decision": False, "informs_sponsor_decision_only": True},
    {"name": "Standalone prognostic network-biomarker assay (no drug selection)", "is_therapeutic": False,
     "is_software": False, "selects_or_doses_another_drug": False,
     "drives_clinical_decision": False, "informs_sponsor_decision_only": False},
]

for p in products:
    pathway, req = classify(p)
    print(f"* {p['name']}\n    -> {pathway}\n    -> requires: {req}\n")
