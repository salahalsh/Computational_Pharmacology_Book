# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 18: Regulatory Science and Clinical Translation
# Section: 18.4 Regulatory Acceptance of AI/ML Tools > 18.4.3 Locked versus Adaptive: the Change Control Plan
# Source file: chapter_18_section_4_ai_ml_regulatory_acceptance.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from sklearn.linear_model import LogisticRegression

rng = np.random.default_rng(4)
def make_data(shift, n=2000):
    """Population whose feature distribution shifts over time (dataset drift)."""
    X = rng.normal(shift, 1, (n, 3))
    y = (X[:, 0] + 0.8*X[:, 1] - 0.5*X[:, 2] + rng.normal(0, 0.5, n) > shift).astype(int)
    return X, y

X0, y0 = make_data(shift=0.0)                      # deploy: train once at baseline
model = LogisticRegression(max_iter=500).fit(X0, y0)
ACTION = 0.80                                       # PCCP: retrain if monthly accuracy < 0.80
retrained_at = None
print(f"{'month':>5} {'accuracy':>9}  status")
for month in range(1, 13):
    Xm, ym = make_data(shift=0.12 * month)          # data drifts steadily each month
    acc = (model.predict(Xm) == ym).mean()
    status = "OK"
    if acc < ACTION and retrained_at is None:
        model = LogisticRegression(max_iter=500).fit(Xm, ym)   # PCCP-authorized retrain
        retrained_at = month
        status = f"DRIFT -> PCCP retrain (acc now {(model.predict(Xm)==ym).mean():.2f})"
    print(f"{month:>5} {acc:>9.2f}  {status}")
print(f"\nDrift caught at month {retrained_at}; the PCCP allowed the update without a new submission.")
