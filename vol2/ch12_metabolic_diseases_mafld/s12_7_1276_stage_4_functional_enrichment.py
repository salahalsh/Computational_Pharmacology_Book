# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.6 Stage 4: Functional Enrichment
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Requires: scipy, statsmodels, pandas, and `intersection` from
# s12_7_1274_stage_2_target_prediction_and.py. Run stages 1 and 2 first in the
# same session. No random number generator is used.
#
# The conventional test below is kept exactly as published, and a second test
# against the disease-gene background is added underneath it. Read both. The
# conventional one cannot return a negative result on this input, and the
# block after it shows why.

import pandas as pd

from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

# Illustrative pathway gene sets (subset; real analysis uses KEGG/Reactome)
pathways = {
    "PPAR signaling":            {"PPARA","PPARG","SREBF1","FASN","SCD","CD36","ACACA","CYP7A1"},
    "TNF / NF-kB inflammation":  {"TNF","IL6","NFKB1","PTGS2","NOS2","TMEM173","TBK1"},
    "Insulin resistance":        {"AKT1","IRS1","SREBF1","PPARG","TNF","LEP","ADIPOQ"},
    "Lipid metabolism / DNL":    {"SREBF1","FASN","SCD","ACACA","PPARA","CD36","PNPLA3"},
    "Bile acid metabolism":      {"CYP7A1","FXR_NR1H4","PPARA"},
    "Fibrosis / TGF-beta":       {"TGFB1","COL1A1","CASP3"},
}
universe = 20000  # approximate protein-coding background

def enrich(target_set, pathways, universe):
    K = len(target_set); rows = []
    for name, genes in pathways.items():
        m = len(genes)                       # pathway size in universe
        k = len(target_set & genes)          # overlap
        if k == 0: continue
        p = hypergeom.sf(k-1, universe, m, K)
        rows.append((name, k, m, ", ".join(sorted(target_set & genes)), p))
    res = pd.DataFrame(rows, columns=["pathway","hits","size","genes","p"])
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    return res.sort_values("q")

enr = enrich(set(intersection), pathways, universe)
pd.set_option("display.max_colwidth", 60)
print("Enrichment against the protein-coding genome (conventional):")
print(enr[["pathway","hits","size","q","genes"]].to_string(index=False))

# ---- Why that table cannot come out any other way ------------------------
single_hit_p = hypergeom.sf(0, universe, 3, len(intersection))
print(f"\nA single overlapping gene in the smallest pathway here already "
      f"gives p = {single_hit_p:.2e}.")
print("Any pathway with one hit is therefore 'significant' and any pathway "
      "with none is skipped,")
print("so the test above has no outcome other than the one printed. The "
      "genome background asks")
print("whether the targets look like a random draw from 20000 genes. They "
      "never could: they were")
print("drawn from a curated MAFLD gene list that was itself assembled from "
      "these same pathways.")

# The question the stage is actually trying to answer: among the disease genes
# the formula COULD have engaged, are these pathways over-represented in the
# ones it does engage?
def enrich_vs_background(target_set, pathways, background):
    K = len(target_set); N = len(background); rows = []
    for name, genes in pathways.items():
        in_bg = genes & background
        m, k = len(in_bg), len(target_set & genes)
        if m == 0:
            continue
        rows.append((name, k, m, round(K * m / N, 2),
                     hypergeom.sf(k-1, N, m, K)))
    res = pd.DataFrame(rows, columns=["pathway","hits","in_background",
                                      "expected","p"])
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    return res.sort_values("q")

enr_bg = enrich_vs_background(set(intersection), pathways, mafld_genes)
print("\nEnrichment against the MAFLD disease-gene list (the set the targets "
      "were drawn from):")
print(enr_bg.round(4).to_string(index=False))
if (enr_bg["q"] >= 0.05).all():
    print("\nNo pathway is enriched on this background. The formula's targets "
          "are spread across")
    print("the MAFLD gene list roughly as chance would spread them, which is "
          "what a multi-target")
    print("formula should look like. The pathways named in section 12.7.6 are "
          "the right ones for")
    print("MAFLD, but it is the disease-gene curation that puts them there, "
          "not a discrimination")
    print("the enrichment test performed. Treat the enrichment as a "
          "description of the target set,")
    print("never as independent confirmation of mechanism (Table 12.9, "
          "'guilt by enrichment').")
