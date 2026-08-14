# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.6 The Gut Microbiome-Liver Axis as a Multi-Kingdom Network > 12.6.6 The Bile Acid-FXR/FGF19 Sub-Network: A Worked Mechanistic Module
# Source file: chapter_12_section_6_gut_microbiome_liver_axis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def bile_acid_fxr_module(metab_df, host_df):
    """Quantify microbial BA transformation and its FXR/CYP7A1 consequences."""
    ba = metab_df[["CA","DCA","LCA"]].copy()
    # Secondary:primary ratio = microbial 7a-dehydroxylation activity
    ba["secondary_primary_ratio"] = (ba["DCA"] + ba["LCA"]) / (ba["CA"].abs() + 1e-6)
    # FXR activation index: weighted by relative FXR agonist potency
    # (CDCA/DCA strong; LCA/CA weaker) - illustrative weights
    potency = {"DCA": 1.0, "LCA": 0.6, "CA": 0.3}
    fxr_index = sum(potency[b] * (metab_df[b] - metab_df[b].mean()) for b in potency)
    out = pd.DataFrame({
        "secondary_primary_ratio": ba["secondary_primary_ratio"],
        "FXR_activation_index": fxr_index,
        "FGF19_host": host_df["FXR_target_FGF19"],
        "CYP7A1_host": host_df["CYP7A1"],
    })
    return out

module = bile_acid_fxr_module(metab_df, host_df)
# Validate the feedback loop: FXR index should correlate + with FGF19, - with CYP7A1
print("Bile-acid-FXR feedback circuit (Spearman):")
for target, expect in [("FGF19_host","+"), ("CYP7A1_host","-")]:
    r, p = spearmanr(module["FXR_activation_index"], module[target])
    print(f"  FXR index vs {target}: rho={r:+.2f} (expected {expect}), p={p:.3g}")
