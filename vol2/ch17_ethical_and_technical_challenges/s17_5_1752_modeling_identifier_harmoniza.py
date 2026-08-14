# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 17: Ethical and Technical Challenges
# Section: 17.5 Data Standardization, Interoperability, and Open Science > 17.5.2 Modeling Identifier Harmonization
# Source file: chapter_17_section_5_data_standardization_open_science.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

expr = pd.DataFrame({                          # dataset A: canonical HGNC symbols
    "gene": ["TP53", "TNF", "IL6", "EGFR", "CDKN2A", "ERBB2", "MTHFR", "NFKB1"],
    "expression": [2.1, 3.4, 1.8, 2.9, 0.7, 3.1, 1.2, 2.5],
})
inter = pd.DataFrame({                          # dataset B: aliases / legacy / case variants
    "gene": ["p53", "TNFA", "IL-6", "EGFR", "p16", "HER2", "mthfr", "NFKB1"],
    "degree": [12, 9, 7, 15, 4, 11, 3, 8],
})

# 1) Naive merge on the raw identifier strings
naive = expr.merge(inter, on="gene", how="inner")
print(f"Naive merge on raw identifiers: {len(naive)}/{len(expr)} genes matched -> {sorted(naive['gene'])}")

# 2) Standardize both to canonical symbols via a synonym map (a shared vocabulary)
synonyms = {"p53": "TP53", "TNFA": "TNF", "IL-6": "IL6", "p16": "CDKN2A",
            "HER2": "ERBB2", "mthfr": "MTHFR"}       # alias -> canonical
canon = lambda g: synonyms.get(g, g).upper()
expr["id"] = expr["gene"].map(canon)
inter["id"] = inter["gene"].map(canon)
std = expr.merge(inter, on="id", how="inner", suffixes=("_A", "_B"))
print(f"After mapping to a common vocabulary: {len(std)}/{len(expr)} genes matched")
print(f"Standardization recovered {len(std)-len(naive)} genes the naive merge silently dropped.")
