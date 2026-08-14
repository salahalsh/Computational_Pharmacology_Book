# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 17: Ethical and Technical Challenges
# Section: 17.2 Reproducibility and Computational Rigor > 17.2.2 Data Leakage: A Silent Failure
# Source file: chapter_17_section_2_reproducibility_computational_rigor.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from sklearn.model_selection import cross_val_score, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression

rng = np.random.default_rng(0)
n, p = 200, 5000
X = rng.normal(0, 1, (n, p))          # random features
y = rng.integers(0, 2, n)             # random labels -> NO real signal (truth = 50%)
cv = StratifiedKFold(5, shuffle=True, random_state=0)

# WRONG: select the 20 features most associated with y using ALL data, THEN cross-validate
F, _ = f_classif(X, y)
top = np.argsort(F)[-20:]
leaky = cross_val_score(LogisticRegression(max_iter=1000), X[:, top], y, cv=cv).mean()

# RIGHT: selection happens INSIDE each training fold, never seeing the held-out fold
pipe = Pipeline([("sel", SelectKBest(f_classif, k=20)),
                 ("clf", LogisticRegression(max_iter=1000))])
correct = cross_val_score(pipe, X, y, cv=cv).mean()

print(f"Truth: labels are random, so honest accuracy should be ~0.50")
print(f"  Leaky   (select on all data): accuracy = {leaky:.2f}  <- inflated mirage")
print(f"  Correct (select inside folds): accuracy = {correct:.2f}  <- reflects reality")
