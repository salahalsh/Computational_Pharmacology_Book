# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 15: Precision Medicine and Patient-Specific Networks
# Section: 15.6 Case Study: Personalized Treatment for Rheumatoid Arthritis > 15.6.3 The Decision-Support Engine
# Source file: chapter_15_section_6_case_study_rheumatoid_arthritis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

# Synovial modules and the biologic each nominates (anti-TNF already failed)
modules = {"Bcell": ["MS4A1", "CD79A", "CD19"],     # -> rituximab (B-cell depletion)
           "IL6":   ["IL6", "IL6R", "STAT3"]}        # -> tocilizumab (IL-6R blockade)

def module_scores(expr):
    return {m: float(np.mean([expr[g] for g in gs])) for m, gs in modules.items()}

def choose_biologic(expr):
    """R4RA rule: in anti-TNF non-responders, a B-cell-poor synovium -> tocilizumab;
    a B-cell-rich synovium -> rituximab."""
    s = module_scores(expr)
    status = "B-cell rich" if s["Bcell"] > 0.5 else "B-cell poor"
    drug = "rituximab" if status == "B-cell rich" else "tocilizumab"
    return s, status, drug

# CYP2C9 activity for the co-prescribed NSAID (pharmacogenomic layer)
cyp2c9 = {"*1": 1.0, "*2": 0.5, "*3": 0.0}
def nsaid_advice(diplotype):
    score = sum(cyp2c9[a] for a in diplotype)
    if score <= 0.5: return "reduce / avoid NSAID (poor CYP2C9 metabolizer)"
    if score <= 1.0: return "standard NSAID dose, monitor"
    return "standard NSAID dose"

patients = {
    "Patient A": {"expr": {"MS4A1":1.4,"CD79A":1.2,"CD19":1.3,"IL6":0.2,"IL6R":0.1,"STAT3":0.0},
                  "cyp2c9": ["*1","*1"]},
    "Patient B": {"expr": {"MS4A1":0.1,"CD79A":0.0,"CD19":0.2,"IL6":1.5,"IL6R":1.3,"STAT3":1.1},
                  "cyp2c9": ["*1","*3"]},
    "Patient C": {"expr": {"MS4A1":0.0,"CD79A":0.1,"CD19":0.0,"IL6":0.9,"IL6R":0.8,"STAT3":0.7},
                  "cyp2c9": ["*3","*3"]},
}

print("RA decision support (all anti-TNF inadequate responders):\n")
for name, p in patients.items():
    s, status, drug = choose_biologic(p["expr"])
    advice = nsaid_advice(p["cyp2c9"])
    print(f"{name}: Bcell={s['Bcell']:.2f}  IL6={s['IL6']:.2f}  -> {status}  -> {drug}")
    print(f"           CYP2C9 {'/'.join(p['cyp2c9'])}: {advice}\n")
