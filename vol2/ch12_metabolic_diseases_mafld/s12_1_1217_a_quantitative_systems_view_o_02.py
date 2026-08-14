# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.1 Pathophysiology of MAFLD/NAFLD > 12.1.7 A Quantitative Systems View of the Multiple-Hit Model
# Source file: chapter_12_section_1_mafld_pathophysiology.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

# Effect sizes are illustrative per-risk-allele weights (log-odds scale);
# HSD17B13 loss-of-function is protective (negative weight).
variant_weights = {
    "PNPLA3_I148M":  0.55,   # rs738409 (strongest)
    "TM6SF2_E167K":  0.35,   # rs58542926
    "MBOAT7":        0.20,   # rs641738
    "GCKR":          0.15,   # rs1260326
    "HSD17B13_LOF": -0.40,   # protective
}

def polygenic_risk_score(genotypes, weights=variant_weights):
    """genotypes: DataFrame of risk-allele dosages (0/1/2) per patient x variant."""
    w = pd.Series(weights)
    variants = genotypes.columns.intersection(w.index)
    prs = genotypes[variants] @ w[variants]
    # Standardize to a z-score for interpretability
    return (prs - prs.mean()) / prs.std(ddof=0)

# Example cohort: two patients from the clinical cases below + others
geno = pd.DataFrame({
    "PNPLA3_I148M": [1, 2, 0, 2, 1],   # Case 1 = CG (1), Case 2 = GG (2)
    "TM6SF2_E167K": [0, 1, 0, 1, 0],
    "MBOAT7":       [1, 0, 2, 1, 0],
    "GCKR":         [1, 1, 0, 2, 1],
    "HSD17B13_LOF": [0, 0, 1, 0, 2],   # patient 5 carries protective LOF
}, index=["Case1","Case2","P3","P4","P5"])

geno["PRS_z"] = polygenic_risk_score(geno)
geno["risk_tertile"] = pd.qcut(geno["PRS_z"], 3, labels=["low","intermediate","high"])
print(geno[["PRS_z","risk_tertile"]].round(2).to_string())
