# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 15: Precision Medicine and Patient-Specific Networks
# Section: 15.4 Patient Stratification Using Network Biomarkers > 15.4.4 Modeling Module-Based Stratification
# Source file: chapter_15_section_4_patient_stratification_network_biomarkers.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

rng = np.random.default_rng(7)

# Disease modules (gene sets) and the biologic that targets each
modules = {"TNF_module": ["TNF", "TNFAIP3", "NFKB1"],
           "IL6_module": ["IL6", "IL6R", "STAT3"],
           "IFN_module": ["IFI27", "MX1", "OAS1"]}
module_drug = {"TNF_module": "anti-TNF (e.g., adalimumab)",
               "IL6_module": "anti-IL6 (e.g., tocilizumab)",
               "IFN_module": "anti-IFN (e.g., anifrolumab)"}
genes = sorted({g for gs in modules.values() for g in gs})

# Cohort: each patient has one hidden dominant module
n = 30
dominant = rng.choice(list(modules), n)
E = pd.DataFrame(rng.normal(0, 1, (n, len(genes))), columns=genes)
for i in range(n):
    for g in modules[dominant[i]]:
        E.loc[i, g] += 3.0                       # dysregulate the dominant module

def module_scores(expr):                          # per-patient module dysregulation
    return {m: expr[gs].mean() for m, gs in modules.items()}

rows = []
for i in range(n):
    scores = module_scores(E.loc[i])
    top = max(scores, key=scores.get)
    rows.append({"dominant_module": top, "recommended": module_drug[top], "true": dominant[i]})
df = pd.DataFrame(rows)

print("Stratification of 30 patients by network-module biomarker:")
print(df["recommended"].value_counts().to_string())
print(f"\nassignment accuracy vs true subtype: {(df['dominant_module'] == df['true']).mean():.0%}")
