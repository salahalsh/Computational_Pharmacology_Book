# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.2 Lipidomic Technologies and Data Structure
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

# ---- 1. Load data ---------------------------------------------------------
# intensities: rows = samples, cols = lipid species (wide format)
# annotation:  index = species, cols = ['class', 'carbons', 'db'] (double bonds)
# metadata:    index = samples, cols = ['group', 'fibrosis_stage', 'PNPLA3']
intensities = pd.read_csv("data/lipidomics_intensities.csv", index_col=0)
annotation  = pd.read_csv("data/lipid_annotation.csv",     index_col=0)
metadata    = pd.read_csv("data/sample_metadata.csv",      index_col=0)

# Align species between matrix and annotation
species = intensities.columns.intersection(annotation.index)
intensities = intensities[species]
annotation  = annotation.loc[species]

# ---- 2. Quality control ---------------------------------------------------
def qc_filter(mat, max_missing=0.30, min_median_intensity=1e3):
    """Drop lipid species with excessive missingness or near-background signal."""
    frac_missing = mat.isna().mean(axis=0)
    keep_missing = frac_missing <= max_missing
    keep_signal  = mat.median(axis=0, skipna=True) >= min_median_intensity
    keep = keep_missing & keep_signal
    print(f"QC: retaining {keep.sum()}/{mat.shape[1]} species "
          f"({(~keep_missing).sum()} dropped for missingness, "
          f"{(~keep_signal).sum()} for low signal)")
    return mat.loc[:, keep]

intensities = qc_filter(intensities)

# ---- 3. Missing-value imputation (half-minimum per species = LOD proxy) ----
def impute_half_min(mat):
    return mat.apply(lambda col: col.fillna(col.min(skipna=True) / 2.0), axis=0)

intensities = impute_half_min(intensities)

# ---- 4. Probabilistic Quotient Normalization (PQN) ------------------------
def pqn_normalize(mat, groups=None):
    """Correct dilution effects: scale each sample by the median quotient
    against a reference (median) sample profile.

    PQN assumes MOST features are unchanged between samples, so that the
    median quotient measures dilution and not biology. When a large share of
    the panel moves with the condition, the median quotient tracks the
    condition instead, and dividing by it removes the effect being studied.
    Pass `groups` and this reports how far that has happened rather than
    leaving it silent: on a 22-species panel with 16 species moving together,
    the estimated factor correlated r = 0.44 with disease status, and the
    planted ceramide marker reached q < 0.05 in 4 runs of 100 with PQN
    against 82 of 100 without it.
    """
    ref = mat.median(axis=0)
    quotients = mat.div(ref, axis=1)          # per-feature quotient
    sample_factor = quotients.median(axis=1)  # robust per-sample dilution factor
    if groups is not None:
        codes = pd.Categorical(groups).codes
        r = np.corrcoef(sample_factor.values, codes)[0, 1]
        print(f"  PQN dilution factor vs sample group: r = {r:+.2f}")
        if abs(r) > 0.3:
            print("  WARNING: the dilution factor tracks the group, so PQN is "
                  "absorbing biology. Check that most features really are "
                  "unchanged before trusting anything downstream of this step.")
    return mat.div(sample_factor, axis=0)

_groups = metadata["group"] if "group" in getattr(metadata, "columns", []) else None
intensities = pqn_normalize(intensities, groups=_groups)

# ---- 5. Log2 transform (variance stabilization) ---------------------------
lipidome = np.log2(intensities + 1.0)
print("Normalized log2 lipidome:", lipidome.shape, "(samples x species)")
