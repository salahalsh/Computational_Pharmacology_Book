# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.6 The Gut Microbiome-Liver Axis as a Multi-Kingdom Network > 12.6.6 The Bile Acid-FXR/FGF19 Sub-Network: A Worked Mechanistic Module
# Source file: chapter_12_section_6_gut_microbiome_liver_axis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Requires: pandas, numpy, scipy, and metab_df / host_df from
# s12_6_1263_measuring_the_microbiome_data.py, plus spearmanr as imported in
# s12_6_1264_constructing_host_microbe_mul.py. Run those listings first in the
# same session. No random number generator is used here.
#
# The denominator below used to read ba["CA"].abs(). That mask existed because
# the simulation in section 12.6.3 produced a negative cholic acid value in
# every one of its 90 samples: .abs() turned a non-physical concentration into
# a plausible-looking ratio, which is worse than an error, because nothing in
# the printed output told the reader anything was wrong. The simulation now
# returns concentrations that are positive by construction, so the mask is
# gone and a non-positive value stops the listing instead.

from scipy.stats import spearmanr

import numpy as np
import pandas as pd

def bile_acid_fxr_module(metab_df, host_df):
    """Quantify microbial BA transformation and its FXR/CYP7A1 consequences.

    Expects bile-acid CONCENTRATIONS in arbitrary units, all strictly
    positive. A ratio of concentrations is only defined on that scale, so the
    listing refuses to compute one from log-scale or centered values.
    """
    ba = metab_df[["CA","DCA","LCA"]].copy()
    nonpositive = (ba <= 0).sum()
    if nonpositive.any():
        offenders = ", ".join(f"{name} in {int(count)} samples"
                              for name, count in nonpositive.items() if count)
        raise ValueError(
            "bile-acid concentrations must be positive, found "
            f"non-positive values: {offenders}. Fix the upstream model or the "
            "units; do not take absolute values, which would hide the problem "
            "behind a number that looks reasonable.")
    # Secondary:primary ratio = microbial 7a-dehydroxylation activity
    ba["secondary_primary_ratio"] = (ba["DCA"] + ba["LCA"]) / ba["CA"]
    # FXR activation index: weighted by relative FXR agonist potency
    # (CDCA/DCA strong; LCA/CA weaker) - illustrative weights
    # Weights are illustrative ranks, not measured EC50 values. The ordering
    # follows the classical FXR agonist potency series CDCA > DCA > LCA > CA
    # (Makishima et al., Science 1999; Parks et al., Science 1999); CDCA is not
    # measured in this panel, so DCA carries the top weight here.
    potency = {"DCA": 1.0, "LCA": 0.6, "CA": 0.3}
    # Receptor occupancy tracks log concentration, so the index is built on
    # log2 concentrations rather than on the raw ones. On the raw scale the
    # most abundant acid would dominate the index through its larger numeric
    # spread rather than through its potency weight.
    log2_ba = np.log2(metab_df[list(potency)])
    fxr_index = sum(potency[b] * (log2_ba[b] - log2_ba[b].mean()) for b in potency)
    out = pd.DataFrame({
        "secondary_primary_ratio": ba["secondary_primary_ratio"],
        "FXR_activation_index": fxr_index,
        "FGF19_host": host_df["FXR_target_FGF19"],
        "CYP7A1_host": host_df["CYP7A1"],
    })
    return out

module = bile_acid_fxr_module(metab_df, host_df)

# The microbial transformation step itself, which the ratio is there to show.
print("Secondary:primary bile-acid ratio by group (median):")
print(module["secondary_primary_ratio"].groupby(metadata["group"]).median().round(2).to_string())

# Validate the feedback loop: FXR index should correlate + with FGF19, - with CYP7A1
print("\nBile-acid-FXR feedback circuit (Spearman):")
for target, expect in [("FGF19_host","+"), ("CYP7A1_host","-")]:
    r, p = spearmanr(module["FXR_activation_index"], module[target])
    sign = "+" if r > 0 else "-"
    verdict = "as expected" if sign == expect else "CONTRADICTS the expected sign"
    print(f"  FXR index vs {target}: rho={r:+.2f} (expected {expect}), "
          f"p={p:.3g} -> {verdict}")
