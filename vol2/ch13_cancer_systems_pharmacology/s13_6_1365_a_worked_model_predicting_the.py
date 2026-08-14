# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 13: Cancer Systems Pharmacology
# Section: 13.6 Integrated Case Study: Network Resistance in EGFR-Mutant Lung Cancer > 13.6.5 A Worked Model: Predicting the Effective Combination
# Source file: chapter_13_section_6_case_study_egfr_nsclc.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def simulate(d_egfr=1.0, d_met=1.0, met_level=0.3, alpha=0.2, steps=400):
    """EGFR / MET -> RAS / PI3K -> survival output.
    met_level: MET input strength (>1 models MET amplification).
    d_egfr, d_met: drug factors in [0,1] (1 = no drug, 0.1 = strong inhibition)."""
    a = {"EGFR": 0.8, "MET": met_level, "RAS": 0.3, "PI3K": 0.3, "OUT": 0.3}
    for _ in range(steps):
        target = {"EGFR": 0.8 * d_egfr,
                  "MET":  met_level * d_met,
                  "RAS":  0.5*a["EGFR"] + 0.5*a["MET"],    # both receptors feed RAS
                  "PI3K": 0.5*a["EGFR"] + 0.5*a["MET"],    # and PI3K (parallel input)
                  "OUT":  0.5*a["RAS"] + 0.5*a["PI3K"]}
        for n in a:
            a[n] = (1 - alpha)*a[n] + alpha*target[n]      # damped update
    return a["OUT"]

def suppression(treated, untreated):
    return 100 * (1 - treated / untreated)

base_lo = simulate(met_level=0.3)                          # MET-low, untreated
base_hi = simulate(met_level=1.5)                          # MET-amplified, untreated
osi_lo  = simulate(d_egfr=0.1, met_level=0.3)              # osimertinib, sensitive
osi_hi  = simulate(d_egfr=0.1, met_level=1.5)              # osimertinib, MET-amplified
combo   = simulate(d_egfr=0.1, d_met=0.1, met_level=1.5)   # osimertinib + MET inhibitor

print(f"MET-low tumor  + osimertinib:            {suppression(osi_lo, base_lo):.0f}% suppression")
print(f"MET-amp tumor  + osimertinib:            {suppression(osi_hi, base_hi):.0f}% suppression")
print(f"MET-amp tumor  + osimertinib + MET inhib: {suppression(combo, base_hi):.0f}% suppression")
