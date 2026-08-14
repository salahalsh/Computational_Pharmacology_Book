# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 14: Immunotherapy and Immune Networks
# Section: 14.4 Predicting Immunotherapy Response > 14.4.4 Modeling Multi-Biomarker Integration
# Source file: chapter_14_section_4_predicting_immunotherapy_response.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score

rng = np.random.default_rng(0)
n = 400

# Four biomarkers, each reading a different step of the cancer-immunity cycle
TMB      = rng.normal(0, 1, n)   # recognition
PDL1     = rng.normal(0, 1, n)   # killing-step brake
inflamed = rng.normal(0, 1, n)   # infiltration
HLA      = rng.normal(0, 1, n)   # presentation

# Response depends on the combination (no single marker determines it)
logit = 0.8*TMB + 0.7*PDL1 + 1.0*inflamed + 0.6*HLA - 0.5 + rng.normal(0, 1.2, n)
response = (1/(1 + np.exp(-logit)) > 0.5).astype(int)

features = {"TMB": TMB, "PD-L1": PDL1, "inflamed_sig": inflamed, "HLA_intact": HLA}

print("Single-biomarker AUC (5-fold CV):")
for name, f in features.items():
    auc = cross_val_score(LogisticRegression(), f.reshape(-1, 1), response,
                          cv=5, scoring="roc_auc").mean()
    print(f"  {name:14s}: {auc:.3f}")

X_all = np.column_stack(list(features.values()))
auc_all = cross_val_score(LogisticRegression(), X_all, response,
                          cv=5, scoring="roc_auc").mean()
print(f"\nIntegrated 4-biomarker model AUC: {auc_all:.3f}")
