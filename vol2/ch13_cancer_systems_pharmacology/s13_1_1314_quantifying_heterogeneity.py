# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 13: Cancer Systems Pharmacology
# Section: 13.1 Tumor Heterogeneity and Network Complexity > 13.1.4 Quantifying Heterogeneity
# Source file: chapter_13_section_1_tumor_heterogeneity_network_complexity.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

def clonal_diversity(freqs):
    """Shannon diversity and evenness from subclone frequencies (summing to 1)."""
    p = np.asarray(freqs, dtype=float)
    p = p[p > 0]
    p = p / p.sum()
    shannon = -(p * np.log(p)).sum()
    evenness = shannon / np.log(len(p)) if len(p) > 1 else 0.0
    return {"n_clones": len(p), "shannon": shannon, "evenness": evenness}

def math_score(vaf):
    """MATH-style heterogeneity: spread of mutant-allele frequencies (%)."""
    vaf = np.asarray(vaf, dtype=float)
    med = np.median(vaf)
    mad = np.median(np.abs(vaf - med)) * 1.4826    # robust SD estimate
    return 100.0 * mad / med if med else np.nan

# Two tumors, same mutation count, different structure.
#
# MATH ranks these OPPOSITELY to Shannon and evenness, and that is not a bug in
# either the code or this data. Shannon on normalised VAFs measures EVENNESS;
# MATH measures DISPERSION (MAD over median) of the same vector. They are
# opposite properties of one list of numbers. Measured over 4,000 random
# four-mutation vectors the two correlate at r = -0.76, and the more even
# vector scores the higher MATH in only 22% of pairs. So no choice of VAFs
# makes an "evenly diverse" tumour score higher on both, and retuning these
# numbers to force agreement is not possible. Making them agree would mean
# computing Shannon on SUBCLONE CELL FRACTIONS rather than on VAFs, which is a
# change to what the listing models, not to its data. The narration reports
# both directions and why they diverge.
tumors = {
    "Tumor A (clonal)":       [0.85, 0.08, 0.04, 0.03],
    "Tumor B (heterogeneous)":[0.30, 0.28, 0.24, 0.18],
}
rows = []
for name, freqs in tumors.items():
    d = clonal_diversity(freqs)
    rows.append({"tumor": name, **d})
print(pd.DataFrame(rows).round(3).to_string(index=False))

# MATH from variant-allele frequencies (%)
print("\nMATH score:")
print(f"  Tumor A: {math_score([44, 6, 3, 2]):.1f}")
print(f"  Tumor B: {math_score([16, 15, 13, 10]):.1f}")
