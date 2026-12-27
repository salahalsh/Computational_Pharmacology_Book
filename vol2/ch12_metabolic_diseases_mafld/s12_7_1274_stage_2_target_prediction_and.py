# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.4 Stage 2: Target Prediction and Disease-Target Assembly
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Requires: pandas, and `actives` from
# s12_7_1273_stage_1_compound_collection_a.py. Run that listing first in the
# same session. No random number generator is used.
#
# Two changes from the first published version, both of which move the case
# study's numbers:
#
# 1. The compound-target table is now FILTERED BY THE ADME SCREEN. It was not,
#    so the stage-1 screen had no downstream effect at all: cinnamaldehyde and
#    atractylenolide III both failed stage 1 and both still contributed
#    targets here. Correcting cinnamaldehyde's DL would have been cosmetic
#    while that disconnect stood.
# 2. Compounds that survive ADME but carry no target annotation, and herbs
#    that therefore contribute nothing, are named in the output.

# Compound -> target edges (illustrative; real data from TCMSP/SwissTargetPrediction)
import pandas as pd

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
ct_all = pd.DataFrame(ct_edges, columns=["compound","target"])

# ---- Carry the ADME screen through, and say what it costs ----------------
active_names = set(actives["compound"])
ct = ct_all[ct_all["compound"].isin(active_names)].reset_index(drop=True)

screened_out = sorted(set(ct_all["compound"]) - active_names)
if screened_out:
    print("Compound-target records discarded because the compound failed the "
          "stage-1 ADME screen:")
    for c in screened_out:
        lost = sorted(ct_all.loc[ct_all["compound"] == c, "target"])
        print(f"  {c}: {len(lost)} target records dropped ({', '.join(lost)})")

no_targets = sorted(active_names - set(ct_all["compound"]))
if no_targets:
    print("\nActive compounds with no target annotation in this table "
          "(they pass ADME but cannot")
    print("enter the network, which is a coverage limit, not evidence of "
          "inactivity):")
    for c in no_targets:
        herb = actives.loc[actives["compound"] == c, "herb"].iloc[0]
        print(f"  {c} ({herb})")

contributing = set(actives.loc[actives["compound"].isin(set(ct["compound"])), "herb"])
silent_herbs = [h for h in actives["herb"].drop_duplicates() if h not in contributing]
if silent_herbs:
    print(f"\nHerbs contributing NO targets to the formula-disease network: "
          f"{', '.join(silent_herbs)}")
    print("Any mechanism the case study goes on to claim belongs to the "
          "remaining herbs only.")

compound_targets = set(ct["target"])

# MAFLD disease genes (illustrative subset of a GeneCards/DisGeNET query)
mafld_genes = {
    "PPARA","PPARG","SREBF1","FASN","SCD","ACACA","CYP7A1","FXR_NR1H4",
    "AKT1","IRS1","TNF","IL6","NFKB1","PTGS2","NOS2","TMEM173","TBK1",
    "CASP3","LEP","ADIPOQ","TGFB1","COL1A1","CD36","PNPLA3"
}

intersection = sorted(compound_targets & mafld_genes)
print(f"\nCompound targets: {len(compound_targets)} | MAFLD genes: {len(mafld_genes)}")
print(f"Formula-disease intersection targets ({len(intersection)}): {intersection}")

# The intersection is a two-sided filter, and the losing side is never shown
# unless it is printed. These MAFLD genes are dropped for want of a predicted
# compound target; TBK1 among them, although section 12.7.5 discusses the
# STING-TBK1-NF-kB axis and the pathway library of stage 4 still lists TBK1.
disease_only = sorted(mafld_genes - compound_targets)
print(f"\nMAFLD genes with no predicted compound target, excluded from the "
      f"network ({len(disease_only)}):")
print(f"  {', '.join(disease_only)}")
print("  TBK1 is excluded for this reason, not because the axis is absent: "
      "the STING arm")
print("  enters the network through TMEM173 alone. Any TBK1 claim in this "
      "case study rests")
print("  on the experimental literature, never on this network.")
