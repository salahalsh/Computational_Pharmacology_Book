# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.3 Stage 1: Compound Collection and ADME Screening
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import numpy as np

# In practice: query TCMSP/ETCM per herb. Here, a structurally realistic table.
compounds = pd.DataFrame([
    # herb, compound, OB(%), DL
    ("Fuling",  "Pachymic acid",       33.6, 0.81),
    ("Fuling",  "Ergosterol peroxide",  40.2, 0.72),
    ("Guizhi",  "Cinnamaldehyde",       31.9, 0.20),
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
    keep = (df["OB"] >= ob_min) & (df["DL"] >= dl_min)
    print(f"ADME screen: {keep.sum()}/{len(df)} compounds pass "
          f"(OB>={ob_min}%, DL>={dl_min})")
    dropped = df.loc[~keep, ["herb","compound","OB","DL"]]
    if len(dropped):
        print("Dropped:\n", dropped.to_string(index=False))
    return df.loc[keep].reset_index(drop=True)

actives = adme_filter(compounds)
print("\nActive constituents per herb:")
print(actives.groupby("herb")["compound"].apply(list))
