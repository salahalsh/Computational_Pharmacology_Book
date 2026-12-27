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

# --- The clustering step the section actually describes ---------------------
# "Clustering patients on module activity yields molecular subtypes." The rule
# above is not that: it reads back the label this script planted, so its accuracy
# is 100 percent by construction and measures nothing. Cluster the module scores
# without looking at `dominant`, then score the clusters against the truth.
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score

S = pd.DataFrame([module_scores(E.loc[i]) for i in range(n)])
labels = KMeans(n_clusters=len(modules), n_init=10, random_state=0).fit_predict(S)
print(f"\nunsupervised k-means on module scores, ARI vs true subtype: "
      f"{adjusted_rand_score(dominant, labels):.2f}")

# --- Why that number is not as impressive as it looks -----------------------
# The dominant module was boosted by 3.0 against unit noise, so the subtypes are
# almost perfectly separated before anyone clusters anything. A method that could
# not recover them here would be broken. The honest test is whether recovery
# survives a weaker signal, so sweep the effect size. Real cohorts sit at the low
# end of this range, not the high end.
print("\neffect size sweep (how far the signal can fall before subtypes blur):")
print(f"  {'boost':>6}  {'rule accuracy':>14}  {'k-means ARI':>12}")
for boost in (3.0, 2.0, 1.0, 0.5, 0.25):
    r2 = np.random.default_rng(7)                 # same draws as above
    dom2 = r2.choice(list(modules), n)
    E2 = pd.DataFrame(r2.normal(0, 1, (n, len(genes))), columns=genes)
    for i in range(n):
        for g in modules[dom2[i]]:
            E2.loc[i, g] += boost
    S2 = pd.DataFrame([{m: E2.loc[i][gs].mean() for m, gs in modules.items()}
                       for i in range(n)])
    acc = np.mean([S2.loc[i].idxmax() == dom2[i] for i in range(n)])
    lab2 = KMeans(n_clusters=len(modules), n_init=10, random_state=0).fit_predict(S2)
    print(f"  {boost:6.2f}  {acc:13.0%}  {adjusted_rand_score(dom2, lab2):12.2f}")
