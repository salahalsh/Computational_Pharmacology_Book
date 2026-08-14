# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 17: Ethical and Technical Challenges
# Section: 17.1 Data Privacy and Patient Confidentiality > 17.1.3 Modeling Re-identification Risk
# Source file: chapter_17_section_1_data_privacy_confidentiality.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

rng = np.random.default_rng(5)
n = 5000
df = pd.DataFrame({
    "age": rng.integers(18, 90, n),
    "zip3": rng.integers(100, 400, n),      # 3-digit ZIP prefix
    "sex": rng.integers(0, 2, n),
    "diagnosis": rng.integers(0, 20, n),    # sensitive attribute
})

def reident_risk(data, quasi):
    """Fraction of records UNIQUE on the quasi-identifiers, and k-anonymity (smallest group)."""
    k = data.groupby(quasi).size().rename("k")
    sizes = data.merge(k, on=quasi)["k"]
    return (sizes == 1).mean(), int(sizes.min())

quasi = ["age", "zip3", "sex"]
risk, kmin = reident_risk(df, quasi)
print(f"Raw 'de-identified' data: {risk:.1%} of records are UNIQUE on {quasi} "
      f"-> re-identifiable (k-anonymity = {kmin})")

gen = df.copy()
gen["age"] = (gen["age"] // 10) * 10        # age -> decade band
gen["zip3"] = gen["zip3"] // 100            # ZIP -> coarser region
risk_g, kmin_g = reident_risk(gen, quasi)
print(f"After generalization:     {risk_g:.1%} unique "
      f"-> re-identifiable (k-anonymity = {kmin_g})")
