# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.6 Dynamic and Spatial Lipid Networks
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Requires: pandas, numpy, and `lipidome` and `metadata` from the earlier
# listings of section 12.5. No random number generator is used.
#
# An index built on a species the panel does not measure used to come back as
# a silent column of NaN: SCD1_18 needs FA(18:1), which the simulated panel in
# s12_5_1252_lipidomic_technologies_and_da_02.py does not contain, so that
# column was blank in every run and the printed table gave no reason. Missing
# inputs are now named.

import numpy as np
import pandas as pd

def desaturation_flux_indices(intensities_linear):
    """Compute enzyme-activity surrogate indices from linear-scale intensities.
    Expects columns to include the named species (sum or specific).
    Indices whose numerator or denominator is absent are reported as such
    rather than returned as a quiet column of NaN."""
    unavailable = {}
    def ratio(name, num, den):
        missing = [s for s in (num, den) if s not in intensities_linear]
        if missing:
            unavailable[name] = missing
            return pd.Series(np.nan, index=intensities_linear.index)
        return intensities_linear[num] / intensities_linear[den]
    idx = pd.DataFrame({
        "SCD1_16": ratio("SCD1_16", "FA(16:1)", "FA(16:0)"),
        "SCD1_18": ratio("SCD1_18", "FA(18:1)", "FA(18:0)"),
        "DNL_index": ratio("DNL_index", "FA(16:0)", "FA(18:2)"),
        "ELOVL6_index": ratio("ELOVL6_index", "FA(18:0)", "FA(16:0)"),
    })
    for name, missing in unavailable.items():
        print(f"  {name}: not computable, the panel does not measure "
              f"{', '.join(missing)}")
    if unavailable:
        print("  Those columns are NaN for that reason, not because the "
              "enzyme activity is zero.")
        print("  Add the species to the panel, or drop the index from the "
              "report.")
    return idx.drop(columns=list(unavailable))

# Recover linear intensities for ratio computation
lin = np.power(2.0, lipidome) - 1.0
print("Enzyme-activity surrogate indices:")
flux_idx = desaturation_flux_indices(lin)
flux_idx["group"] = metadata.loc[flux_idx.index, "group"].values
print("\nMedian index by group:")
print(flux_idx.groupby("group").median(numeric_only=True).round(3).to_string())
