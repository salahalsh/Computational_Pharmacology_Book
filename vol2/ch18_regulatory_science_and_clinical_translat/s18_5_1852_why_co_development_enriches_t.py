# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 18: Regulatory Science and Clinical Translation
# Section: 18.5 Companion Diagnostics and Model-Informed Drug Development > 18.5.2 Why Co-Development Enriches Trials
# Source file: chapter_18_section_5_companion_diagnostics_midd.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

z_alpha, z_beta = 1.96, 0.84          # two-sided alpha=0.05, power=0.80
prevalence = 0.35                     # fraction biomarker-positive
effect_pos, effect_neg = 0.5, 0.0     # standardized drug effect in positive / negative patients

def n_per_arm(effect):
    return int(np.ceil(2 * (z_alpha + z_beta)**2 / effect**2))

# All-comers: the effect is DILUTED by everyone who cannot benefit
effect_allcomers = prevalence * effect_pos + (1 - prevalence) * effect_neg
n_all = n_per_arm(effect_allcomers)

# Enrichment: only biomarker-positive patients enrolled (CDx-selected) -> full effect
n_enrich = n_per_arm(effect_pos)
screened = int(np.ceil(2 * n_enrich / prevalence))     # screen to find enough positives

print(f"All-comers trial: diluted effect {effect_allcomers:.3f} -> {2*n_all} patients treated")
print(f"Enrichment trial: full effect {effect_pos:.3f} -> {2*n_enrich} treated (screened ~{screened})")
print(f"Co-development cuts the treated population {2*n_all/(2*n_enrich):.1f}-fold.")
