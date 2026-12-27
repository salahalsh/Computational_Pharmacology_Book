# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.3 Stage 1: Compound Collection and ADME Screening
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Runs standalone. Requires: pandas, numpy. No random number generator is
# used, so the screen is reproducible.
#
# CORRECTION, and it changes the case study. Cinnamaldehyde's drug-likeness
# was printed here as 0.20. TCMSP gives 0.02. At 0.02 the marker constituent
# of Guizhi fails the DL >= 0.18 cutoff, and since the only other Guizhi
# constituent in this table carries no target annotation, Guizhi contributes
# nothing to the formula-disease network. The next listing reports that
# consequence rather than leaving it to be discovered. The digit is corrected
# here; the conclusion is allowed to move.

import pandas as pd
import numpy as np

# In practice: query TCMSP/ETCM per herb. Here, a structurally realistic table.
# OB and DL values follow the TCMSP entries for the four herbs of
# Lingguizhugan decoction (tcmsp-e.com), rounded to one and two decimals.
compounds = pd.DataFrame([
    # herb, compound, OB(%), DL
    ("Fuling",  "Pachymic acid",       33.6, 0.81),
    ("Fuling",  "Ergosterol peroxide",  40.2, 0.72),
    # TCMSP: cinnamaldehyde DL = 0.02, not 0.20. It is a 132 Da aldehyde with
    # one ring and no hydrogen-bond donor, far from the drug-like centroid
    # TCMSP scores against, so the low value is what the model should give.
    ("Guizhi",  "Cinnamaldehyde",       31.9, 0.02),
    ("Guizhi",  "Beta-sitosterol",      36.9, 0.75),
    ("Baizhu",  "Atractylenolide I",    37.4, 0.15),   # DL below cutoff
    ("Baizhu",  "Atractylenolide III",  68.0, 0.17),   # DL below cutoff
    ("Baizhu",  "8-beta-ethoxy-atractylenolide", 35.9, 0.21),
    ("Gancao",  "Glycyrrhizin",          9.9, 0.55),   # OB below cutoff
    ("Gancao",  "Liquiritigenin",       32.8, 0.18),
    ("Gancao",  "Isoliquiritigenin",    41.5, 0.12),   # DL below cutoff
    ("Gancao",  "Licochalcone A",       40.8, 0.29),
    ("Gancao",  "Glabridin",            53.2, 0.47),
    ("Gancao",  "Formononetin",         69.7, 0.21),
    ("Gancao",  "Kaempferol",           41.9, 0.24),
    ("Gancao",  "Quercetin",            46.4, 0.28),
], columns=["herb", "compound", "OB", "DL"])

def adme_filter(df, ob_min=30.0, dl_min=0.18):
    """Conventional TCMSP screen: OB >= 30% and DL >= 0.18.

    Both are heuristics from the TCMSP platform, not measured exposure. See
    section 12.7.10 (Table 12.9) on why a compound failing them is a flag for
    sensitivity analysis rather than a biological verdict.
    """
    keep = (df["OB"] >= ob_min) & (df["DL"] >= dl_min)
    print(f"ADME screen: {keep.sum()}/{len(df)} compounds pass "
          f"(OB>={ob_min}%, DL>={dl_min})")
    dropped = df.loc[~keep, ["herb","compound","OB","DL"]].copy()
    if len(dropped):
        dropped["failed"] = np.where(dropped["OB"] < ob_min,
                                     np.where(dropped["DL"] < dl_min, "OB and DL", "OB"),
                                     "DL")
        print("Dropped:\n", dropped.to_string(index=False))
    return df.loc[keep].reset_index(drop=True)

actives = adme_filter(compounds)

# Report every herb, including any that loses all of its constituents, so an
# empty herb is visible instead of being skipped by the groupby.
print("\nActive constituents per herb:")
by_herb = actives.groupby("herb")["compound"].apply(list)
for herb in compounds["herb"].drop_duplicates():
    kept = by_herb.get(herb, [])
    print(f"  {herb:8s} {len(kept)} of "
          f"{int((compounds['herb'] == herb).sum()):d}: "
          f"{kept if kept else 'NONE PASS THE SCREEN'}")
print("\nGuizhi is now represented only by beta-sitosterol: its marker "
      "constituent cinnamaldehyde")
print("fails on DL = 0.02. Whether the herb still reaches the network depends "
      "on whether")
print("beta-sitosterol carries any target annotation, which the next listing "
      "checks.")
