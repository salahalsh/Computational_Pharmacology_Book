# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.6 Stage 4: Functional Enrichment
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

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
print(enr[["pathway","hits","size","q","genes"]].to_string(index=False))
