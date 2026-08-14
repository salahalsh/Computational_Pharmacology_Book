# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 18: Regulatory Science and Clinical Translation
# Section: 18.2 Validation and Qualification of Computational Models > 18.2.3 Modeling the Credibility Requirement
# Source file: chapter_18_section_2_computational_model_credibility.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

levels = {"low": 1, "medium": 2, "high": 3}

def model_risk(influence, consequence):
    """Model risk = model influence on the decision x consequence of an error (ASME V&V 40)."""
    return levels[influence] * levels[consequence]

def credibility_tier(risk):
    if risk <= 2: return ("Basic", "code verification + limited validation vs some data")
    if risk <= 4: return ("Enhanced", "code+solution verification, validation vs independent data, sensitivity analysis")
    return ("High", "full VVUQ: verification, validation vs clinical data, uncertainty quantification, applicability analysis")

contexts = [
    {"cou": "Supporting evidence for a dose (alongside a trial)",    "influence": "low",  "consequence": "medium"},
    {"cou": "Primary basis to WAIVE a dedicated dose-finding trial", "influence": "high", "consequence": "high"},
    {"cou": "Rank internal candidates in early discovery",          "influence": "high", "consequence": "low"},
]

for c in contexts:
    r = model_risk(c["influence"], c["consequence"])
    tier, activities = credibility_tier(r)
    print(f"COU: {c['cou']}")
    print(f"   influence={c['influence']}, consequence={c['consequence']} -> model risk={r} -> {tier} credibility")
    print(f"   V&V: {activities}\n")
