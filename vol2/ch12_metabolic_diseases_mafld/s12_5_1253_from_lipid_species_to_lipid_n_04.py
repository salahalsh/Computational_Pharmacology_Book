# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.3 From Lipid Species to Lipid Networks: Reconstruction Methods
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Requires: scipy, statsmodels, pandas, and `sig_up`, `lipidome` and
# `annotation` from earlier listings. Note the order: sig_up is defined in
# s12_5_1254_lipotoxic_mediators_as_networ.py, which is the NEXT file by
# name, so this listing must be run after it rather than before it.
# No random number generator is used.
#
# Two defects were fixed here, and the second is the subtler one.
#
# 1. The published version tested over-representation only, with
#    hypergeom.sf(k-1, ...). Section 12.5.3 reads the result as showing
#    "depletion of PUFA", and a one-sided over-representation test can never
#    show depletion: at k = 0 it returns p = 1.0 by definition.
#
# 2. Reporting the SMALLER of the two tails is not a p-value. Picking the
#    smaller of two dependent tests is itself a selection, so under the null
#    the quantity is not uniform on [0, 1]. Summed exactly over the support at
#    N=120, m=40, K=24 it rejects at 8.8% against a nominal 5%, and its mean is
#    0.326. The comparison is with 0.568, the mean of either valid test at these
#    settings, not with 0.5: a p-value on a discrete statistic averages above a
#    half, so 0.5 would be the wrong yardstick. That nearly doubles the
#    false-positive rate before any FDR correction is applied, so correcting
#    it afterwards does not rescue it.
#
#    The fix is Fisher's own two-sided definition: sum the probability of
#    every outcome no more likely than the one observed. It is exact for the
#    hypergeometric, needs no doubling rule, and at the same settings it
#    rejects at 2.8%, conservative as any exact test on a discrete statistic
#    must be.
#
# 3. SFA, MUFA and PUFA PARTITION the background, so the three tests are not
#    independent: depleting one forces the others up. Three tests carry two
#    degrees of freedom. The composition question is therefore asked once, by
#    an omnibus test on the whole 3 x 2 table, with the per-category tests
#    kept as post-hoc description rather than as three separate findings.

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, chi2_contingency


def _two_sided_hypergeom(k, N, m, K):
    """Fisher's two-sided exact p: P(every outcome no more likely than k).

    Returns the one-sided tails alongside it, because the direction is what
    the prose needs and a two-sided p cannot supply it.
    """
    support = np.arange(max(0, K - (N - m)), min(m, K) + 1)
    pmf = hypergeom.pmf(support, N, m, K)
    obs = hypergeom.pmf(k, N, m, K)
    p_two = float(pmf[pmf <= obs * (1 + 1e-9)].sum())
    return (min(p_two, 1.0),
            float(hypergeom.sf(k - 1, N, m, K)),     # P(X >= k)
            float(hypergeom.cdf(k, N, m, K)))        # P(X <= k)

def lipid_set_enrichment(query, background, annotation, feature="class"):
    """Hypergeometric test of lipid categories in a query set, both tails."""
    bg = [s for s in background if s in annotation.index]
    q  = [s for s in query      if s in annotation.index]
    N, K = len(bg), len(q)
    if feature == "saturation":
        cat = lambda s: ("SFA" if annotation.loc[s,"db"]==0
                         else "MUFA" if annotation.loc[s,"db"]==1 else "PUFA")
    else:
        cat = lambda s: annotation.loc[s, feature]
    bg_cat = pd.Series({s: cat(s) for s in bg})
    q_cat  = pd.Series({s: cat(s) for s in q})
    rows = []
    for c in bg_cat.unique():
        m = int((bg_cat == c).sum())      # successes in background
        k = int((q_cat  == c).sum())      # successes in query
        expected = K * m / N if N else float("nan")
        p_two, p_over, p_under = _two_sided_hypergeom(k, N, m, K)
        # The two-sided p carries the evidence; the tails carry only the sign.
        direction = "enriched" if k > expected else ("depleted" if k < expected
                                                     else "as expected")
        rows.append((c, k, K, m, N, round(expected, 2), direction,
                     p_over, p_under, p_two))
    res = pd.DataFrame(rows, columns=["category","query_hits","query_n",
                                      "bg_hits","bg_n","expected","direction",
                                      "p_enriched","p_depleted",
                                      "p"]).sort_values("p")
    from statsmodels.stats.multitest import multipletests
    # Post-hoc only. The categories partition the background, so these tests
    # are negatively dependent and the omnibus test below is the primary one.
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    return res


def saturation_composition_test(query, background, annotation):
    """The primary question, asked once: does the query's saturation
    composition differ from the background's at all?

    One omnibus test on the 3 x 2 table, two degrees of freedom, instead of
    three dependent category tests. If this does not reject, no per-category
    claim should be made however small an individual q-value looks.
    """
    bg = [s for s in background if s in annotation.index]
    q = [s for s in query if s in annotation.index]
    cat = lambda s: ("SFA" if annotation.loc[s, "db"] == 0
                     else "MUFA" if annotation.loc[s, "db"] == 1 else "PUFA")
    cats = ["SFA", "MUFA", "PUFA"]
    in_q = [sum(1 for s in q if cat(s) == c) for c in cats]
    # the comparison group is the background MINUS the query, so the two
    # columns are disjoint; using the full background double-counts the query
    rest = [sum(1 for s in bg if cat(s) == c) - n for c, n in zip(cats, in_q)]
    table = np.array([in_q, rest])
    keep = table.sum(axis=0) > 0
    chi2, p, dof, exp = chi2_contingency(table[:, keep])
    small = int((exp < 5).sum())
    return {"table": pd.DataFrame(table, index=["query", "rest of background"],
                                  columns=cats),
            "chi2": chi2, "dof": dof, "p": p,
            "cells_with_expected_below_5": small}

# Enrichment of saturation category among MASH-elevated species
omni = saturation_composition_test(sig_up, lipidome.columns, annotation)
print("Composition of the MASH-elevated species against the rest of the panel:")
print(omni["table"].to_string())
print(f"\nOmnibus chi-square = {omni['chi2']:.3f}, {omni['dof']} df, "
      f"p = {omni['p']:.4f}")
if omni["cells_with_expected_below_5"]:
    print(f"  CAUTION: {omni['cells_with_expected_below_5']} cell(s) have an "
          f"expected count below 5, so the chi-square approximation is weak "
          f"here;\n  read the exact per-category tests below instead.")
print("\nPer-category exact tests (post-hoc; the categories partition the "
      "panel, so\nthey are not three independent findings):")
enr = lipid_set_enrichment(sig_up, lipidome.columns, annotation, feature="saturation")
print(enr.to_string(index=False))
hit = enr[enr["q"] < 0.05]
if hit.empty:
    print(f"\nNothing survives FDR at q<0.05. With {enr['bg_n'].iloc[0]} "
          f"annotated species in the background and")
    print(f"{enr['query_n'].iloc[0]} in the query, the smallest attainable "
          f"p-value in this panel is already")
    print("close to the threshold, so read the direction column and the "
          "observed-versus-expected")
    print("counts, and do not report the saturation shift as significant from "
          "a panel this size.")
else:
    print("\nSignificant at q<0.05: "
          + ", ".join(f"{r.category} ({r.direction})" for r in hit.itertuples()))
