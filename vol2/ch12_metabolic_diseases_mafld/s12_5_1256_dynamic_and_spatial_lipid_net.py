# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.6 Dynamic and Spatial Lipid Networks
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def desaturation_flux_indices(intensities_linear):
    """Compute enzyme-activity surrogate indices from linear-scale intensities.
    Expects columns to include the named species (sum or specific)."""
    def ratio(num, den):
        if num in intensities_linear and den in intensities_linear:
            return intensities_linear[num] / intensities_linear[den]
        return pd.Series(np.nan, index=intensities_linear.index)
    idx = pd.DataFrame({
        "SCD1_16": ratio("FA(16:1)", "FA(16:0)"),
        "SCD1_18": ratio("FA(18:1)", "FA(18:0)"),
        "DNL_index": ratio("FA(16:0)", "FA(18:2)"),
        "ELOVL6_index": ratio("FA(18:0)", "FA(16:0)"),
    })
    return idx

# Recover linear intensities for ratio computation
lin = np.power(2.0, lipidome) - 1.0
flux_idx = desaturation_flux_indices(lin)
flux_idx["group"] = metadata.loc[flux_idx.index, "group"].values
print(flux_idx.groupby("group").median(numeric_only=True))
