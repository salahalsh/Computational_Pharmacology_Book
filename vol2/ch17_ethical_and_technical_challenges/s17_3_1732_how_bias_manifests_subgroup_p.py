# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 17: Ethical and Technical Challenges
# Section: 17.3 Bias in AI Models and Training Data > 17.3.2 How Bias Manifests: Subgroup Performance Gaps
# Source file: chapter_17_section_3_bias_fairness_ai.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from sklearn.linear_model import LogisticRegression

rng = np.random.default_rng(7)
def make_group(nsamp, boundary, noise=0.6):
    """Group with its own feature-outcome relationship (boundary shifts the decision)."""
    X = rng.normal(0, 1, (nsamp, 4))
    y = (X[:, 0] + X[:, 1] - boundary + rng.normal(0, noise, nsamp) > 0).astype(int)
    return X, y

XA, yA = make_group(900, boundary=0.0)            # majority group A
XB, yB = make_group(100, boundary=1.0)            # minority group B (different relationship)
XA_tr, yA_tr, XA_te, yA_te = XA[:700], yA[:700], XA[700:], yA[700:]
XB_tr, yB_tr, XB_te, yB_te = XB[:70], yB[:70], XB[70:], yB[70:]
X_tr, y_tr = np.vstack([XA_tr, XB_tr]), np.concatenate([yA_tr, yB_tr])
acc = lambda m, X, y: (m.predict(X) == y).mean()

m1 = LogisticRegression(max_iter=500).fit(X_tr, y_tr)   # trained on imbalanced cohort
gA, gB = acc(m1, XA_te, yA_te), acc(m1, XB_te, yB_te)
print(f"Imbalanced model:  group A = {gA:.2f}   group B = {gB:.2f}   fairness gap = {gA-gB:+.2f}")

# Mitigation: upweight the minority group so it is not drowned out
w = np.concatenate([np.ones(len(yA_tr)), np.full(len(yB_tr), 4.0)])
m2 = LogisticRegression(max_iter=500).fit(X_tr, y_tr, sample_weight=w)
gA2, gB2 = acc(m2, XA_te, yA_te), acc(m2, XB_te, yB_te)
print(f"After reweighting: group A = {gA2:.2f}   group B = {gB2:.2f}   fairness gap = {gA2-gB2:+.2f}")
