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
# The published version tested over-representation only, with
# hypergeom.sf(k-1, ...). Section 12.5.3 reads the result as showing
# "depletion of PUFA", and a one-sided over-representation test can never show
# depletion: at k = 0 it returns p = 1.0 by definition. Both tails are now
# reported and the direction is named.

from scipy.stats import hypergeom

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
        p_over  = hypergeom.sf(k-1, N, m, K)   # P(X >= k), over-representation
        p_under = hypergeom.cdf(k,  N, m, K)   # P(X <= k), under-representation
        if p_over <= p_under:
            direction, p = "enriched", p_over
        else:
            direction, p = "depleted", p_under
        rows.append((c, k, K, m, N, round(expected, 2), direction,
                     p_over, p_under, p))
    res = pd.DataFrame(rows, columns=["category","query_hits","query_n",
                                      "bg_hits","bg_n","expected","direction",
                                      "p_enriched","p_depleted",
                                      "p"]).sort_values("p")
    from statsmodels.stats.multitest import multipletests
    # One test per category, each already reduced to its smaller tail, so the
    # FDR correction runs over the categories and not over the two tails.
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    return res

# Enrichment of saturation category among MASH-elevated species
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
