# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.3 From Lipid Species to Lipid Networks: Reconstruction Methods
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from scipy.stats import hypergeom

def lipid_set_enrichment(query, background, annotation, feature="class"):
    """Hypergeometric enrichment of lipid categories in a query set."""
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
        # P(X >= k) for drawing K from N with m successes
        p = hypergeom.sf(k-1, N, m, K)
        rows.append((c, k, K, m, N, p))
    res = pd.DataFrame(rows, columns=["category","query_hits","query_n",
                                      "bg_hits","bg_n","p"]).sort_values("p")
    from statsmodels.stats.multitest import multipletests
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    return res

# Enrichment of saturation category among MASH-elevated species
enr = lipid_set_enrichment(sig_up, lipidome.columns, annotation, feature="saturation")
print(enr.to_string(index=False))
