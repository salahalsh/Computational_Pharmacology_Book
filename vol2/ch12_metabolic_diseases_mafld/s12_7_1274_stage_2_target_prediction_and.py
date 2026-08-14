# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.4 Stage 2: Target Prediction and Disease-Target Assembly
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Compound -> target edges (illustrative; real data from TCMSP/SwissTargetPrediction)
ct_edges = [
    ("Cinnamaldehyde", t) for t in ["PPARG","PTGS2","NFKB1","TNF","NOS2"]
] + [
    ("Liquiritigenin", t) for t in ["PPARA","PPARG","ESR1","AKT1","CYP7A1"]
] + [
    ("Licochalcone A", t) for t in ["TNF","IL6","NFKB1","PTGS2","AKT1","SREBF1"]
] + [
    ("Glabridin",      t) for t in ["PPARG","SREBF1","FASN","AKT1"]
] + [
    ("Formononetin",   t) for t in ["ESR1","PPARG","AKT1","IL6","TMEM173"]
] + [
    ("Kaempferol",     t) for t in ["AKT1","TNF","IL6","PPARG","CASP3","PTGS2"]
] + [
    ("Quercetin",      t) for t in ["AKT1","TNF","IL6","PPARA","SREBF1","NFKB1","CYP7A1","TMEM173"]
] + [
    ("Pachymic acid",  t) for t in ["PPARG","NFKB1","PTGS2"]
] + [
    ("Atractylenolide III", t) for t in ["TNF","IL6","NOS2"]
]
ct = pd.DataFrame(ct_edges, columns=["compound","target"])
compound_targets = set(ct["target"])

# MAFLD disease genes (illustrative subset of a GeneCards/DisGeNET query)
mafld_genes = {
    "PPARA","PPARG","SREBF1","FASN","SCD","ACACA","CYP7A1","FXR_NR1H4",
    "AKT1","IRS1","TNF","IL6","NFKB1","PTGS2","NOS2","TMEM173","TBK1",
    "CASP3","LEP","ADIPOQ","TGFB1","COL1A1","CD36","PNPLA3"
}

intersection = sorted(compound_targets & mafld_genes)
print(f"Compound targets: {len(compound_targets)} | MAFLD genes: {len(mafld_genes)}")
print(f"Formula-disease intersection targets ({len(intersection)}): {intersection}")
