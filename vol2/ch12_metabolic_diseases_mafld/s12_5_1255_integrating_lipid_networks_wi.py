# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.5 Integrating Lipid Networks with the Enzymatic and Genetic Network
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# ---- 1. Rule-based lipid -> enzyme mapping --------------------------------
import numpy as np
import pandas as pd
import networkx as nx

def map_lipid_to_enzymes(species, annotation):
    """Assign candidate enzymes to each lipid species from structural features.
    Rules are illustrative; a production version would use a curated
    reaction database (e.g., Reactome/RefMet/SwissLipids)."""
    edges = []
    for sp in species:
        if sp not in annotation.index:
            continue
        cls = annotation.loc[sp, "class"]; db = int(annotation.loc[sp, "db"])
        carb = int(annotation.loc[sp, "carbons"])
        if db >= 1 and cls in {"TAG", "DAG", "PC", "PE", "CE"}:
            edges.append((sp, "SCD1"))            # monounsaturation
        if db >= 3:
            edges.append((sp, "FADS1")); edges.append((sp, "FADS2"))  # PUFA
        if cls == "TAG":
            edges.append((sp, "DGAT2"))
        if cls in {"Cer"}:
            edges.append((sp, "CERS6")); edges.append((sp, "SPTLC1"))
        if cls in {"PC", "LPC"}:
            edges.append((sp, "LPCAT1"))
        if carb >= 18 and cls in {"TAG", "DAG"}:
            edges.append((sp, "ELOVL6"))
    return edges

edges = map_lipid_to_enzymes(lipidome.columns, annotation)
B = nx.Graph()
B.add_nodes_from(lipidome.columns, bipartite="lipid")
B.add_nodes_from({e[1] for e in edges}, bipartite="enzyme")
B.add_edges_from(edges)

# Enzyme "load" = number of measured species it controls (bipartite degree)
enzyme_nodes = [n for n, d in B.nodes(data=True) if d.get("bipartite") == "enzyme"]
enzyme_load = pd.Series({e: B.degree(e) for e in enzyme_nodes}).sort_values(ascending=False)
print("Enzyme control load (species per enzyme):")
print(enzyme_load.to_string())

# ---- 2. Genotype -> lipidome effect (PNPLA3 strata) -----------------------
def genotype_lipid_effect(lipidome, metadata, gene="PNPLA3",
                          risk="CG_GG", ref="CC"):
    geno = metadata.loc[lipidome.index, gene]
    risk_idx = geno.index[geno == risk]; ref_idx = geno.index[geno == ref]
    eff = {}
    for sp in lipidome.columns:
        d = lipidome.loc[risk_idx, sp].mean() - lipidome.loc[ref_idx, sp].mean()
        eff[sp] = d
    return pd.Series(eff, name=f"{gene}_{risk}_vs_{ref}_log2diff")

pnpla3_eff = genotype_lipid_effect(lipidome, metadata)
# Which enzyme's substrate set is most shifted by the risk genotype?
enz_effect = {}
for e in enzyme_nodes:
    subs = [n for n in B.neighbors(e)]
    enz_effect[e] = pnpla3_eff.reindex(subs).mean()
enz_effect = pd.Series(enz_effect).sort_values(key=np.abs, ascending=False)
print("\nMean PNPLA3-risk lipid shift per enzyme module:")
print(enz_effect.to_string())
