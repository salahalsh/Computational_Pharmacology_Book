# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 17: Ethical and Technical Challenges
# Section: 17.4 Interpretability and Explainable AI > 17.4.3 Modeling Interpretability
# Source file: chapter_17_section_4_interpretability_explainable_ai.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.inspection import permutation_importance
from sklearn.model_selection import train_test_split

rng = np.random.default_rng(3)
n = 1500
feats = ["age", "biomarker1", "biomarker2", "biomarker3", "noise1", "noise2"]
X = rng.normal(0, 1, (n, 6))
# true risk depends on age(+), biomarker1(+), biomarker2(-); the rest are noise
y = (1.2*X[:,0] + 1.5*X[:,1] - 1.3*X[:,2] + rng.normal(0, 0.7, n) > 0).astype(int)
Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.3, random_state=0)

lr = LogisticRegression(max_iter=1000).fit(Xtr, ytr)          # interpretable by design
gb = GradientBoostingClassifier(random_state=0).fit(Xtr, ytr) # black box
print(f"Accuracy - interpretable: {(lr.predict(Xte)==yte).mean():.3f}   "
      f"black box: {(gb.predict(Xte)==yte).mean():.3f}")

print("\nInterpretable model explains itself (signed coefficients):")
for f, c in sorted(zip(feats, lr.coef_[0]), key=lambda t: -abs(t[1])):
    print(f"   {f:11s} {c:+.2f}  ({'raises' if c > 0 else 'lowers'} risk)")

print("\nBlack box needs a post-hoc method (permutation importance, unsigned):")
imp = permutation_importance(gb, Xte, yte, n_repeats=10, random_state=0).importances_mean
for f, v in sorted(zip(feats, imp), key=lambda t: -t[1])[:3]:
    print(f"   {f:11s} {v:+.3f}")
