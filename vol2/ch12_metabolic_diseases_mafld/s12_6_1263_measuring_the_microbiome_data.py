# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.6 The Gut Microbiome-Liver Axis as a Multi-Kingdom Network > 12.6.3 Measuring the Microbiome: Data Types and Statistical Peculiarities
# Source file: chapter_12_section_6_gut_microbiome_liver_axis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

def simulate_microbiome_multiomics(n_healthy=45, n_mash=45, seed=7):
    """Synthesize a coupled taxa x metabolite x host dataset with a
    dysbiosis signature (Proteobacteria up, SCFA-producers & SCFAs down,
    secondary bile acids & LPS up in MASH)."""
    rng = np.random.default_rng(seed)
    taxa = ["Faecalibacterium","Roseburia","Bacteroides","Prevotella",
            "Akkermansia","Escherichia_Shigella","Klebsiella","Clostridium_XIVa",
            "Lactobacillus","Bilophila"]
    metabolites = ["butyrate","propionate","acetate","DCA","LCA","CA",
                   "LPS","TMAO","ethanol","indole_3_propionate"]
    host = ["FXR_target_FGF19","TLR4_inflammation","CYP7A1","SREBP1c_lipogenesis",
            "tight_junction_ZO1"]
    n = n_healthy + n_mash
    disease = np.array([0.0]*n_healthy + [1.0]*n_mash)

    # Latent dysbiosis axis raises pathobionts, lowers SCFA producers
    dys = disease + rng.normal(0, 0.5, n)
    tax_effect = {"Faecalibacterium":-1.2,"Roseburia":-1.0,"Bacteroides":-0.3,
                  "Prevotella":-0.4,"Akkermansia":-0.8,"Escherichia_Shigella":+1.3,
                  "Klebsiella":+1.1,"Clostridium_XIVa":+0.6,"Lactobacillus":-0.5,
                  "Bilophila":+0.7}
    counts = {}
    for t in taxa:
        mu = 6 + tax_effect[t]*dys + rng.normal(0, 0.4, n)
        counts[t] = np.round(np.power(2.0, np.clip(mu, 0, None))).astype(int)
    taxa_df = pd.DataFrame(counts, index=[f"S{i:03d}" for i in range(n)])

    # Metabolites tied to producers (function-first coupling)
    scfa_producers = taxa_df[["Faecalibacterium","Roseburia"]].apply(np.log1p).mean(axis=1)
    dehydroxylators = np.log1p(taxa_df["Clostridium_XIVa"])
    gram_neg = taxa_df[["Escherichia_Shigella","Klebsiella"]].apply(np.log1p).mean(axis=1)
    met = pd.DataFrame(index=taxa_df.index)
    met["butyrate"] = 1.0*scfa_producers + rng.normal(0,0.3,n)
    met["propionate"] = 0.8*scfa_producers + rng.normal(0,0.3,n)
    met["acetate"] = 0.6*scfa_producers + rng.normal(0,0.3,n)
    met["DCA"] = 0.9*dehydroxylators + 0.4*disease + rng.normal(0,0.3,n)   # secondary BA
    met["LCA"] = 0.8*dehydroxylators + 0.4*disease + rng.normal(0,0.3,n)
    met["CA"]  = -0.5*dehydroxylators + rng.normal(0,0.3,n)                # primary BA consumed
    met["LPS"] = 1.0*gram_neg + rng.normal(0,0.3,n)
    met["TMAO"] = 0.5*disease + rng.normal(0,0.4,n)
    met["ethanol"] = 0.7*np.log1p(taxa_df["Klebsiella"]) + rng.normal(0,0.3,n)
    met["indole_3_propionate"] = 0.8*np.log1p(taxa_df["Lactobacillus"]) + rng.normal(0,0.3,n)

    # Host readouts driven by metabolites (the axis endpoints)
    hostd = pd.DataFrame(index=taxa_df.index)
    hostd["FXR_target_FGF19"] = 0.9*met["DCA"] + 0.6*met["LCA"] + rng.normal(0,0.3,n)
    hostd["CYP7A1"] = -0.8*hostd["FXR_target_FGF19"] + rng.normal(0,0.3,n)     # FXR feedback
    hostd["TLR4_inflammation"] = 0.9*met["LPS"] + 0.3*disease + rng.normal(0,0.3,n)
    hostd["SREBP1c_lipogenesis"] = 0.5*met["acetate"] + 0.5*disease + rng.normal(0,0.3,n)
    hostd["tight_junction_ZO1"] = 0.8*met["butyrate"] - 0.5*disease + rng.normal(0,0.3,n)

    meta = pd.DataFrame({"group": ["Healthy"]*n_healthy + ["MASH"]*n_mash},
                        index=taxa_df.index)
    return taxa_df, met, hostd, meta

taxa_df, metab_df, host_df, metadata = simulate_microbiome_multiomics()

# ---- Compositional preprocessing: prevalence filter + CLR ----------------
def clr_transform(counts, pseudocount=0.5, min_prevalence=0.1):
    """Centered log-ratio transform for compositional microbiome data."""
    prevalence = (counts > 0).mean(axis=0)
    counts = counts.loc[:, prevalence >= min_prevalence]
    comp = counts + pseudocount
    comp = comp.div(comp.sum(axis=1), axis=0)         # to proportions
    log_comp = np.log(comp)
    clr = log_comp.sub(log_comp.mean(axis=1), axis=0) # subtract per-sample geometric mean
    return clr

taxa_clr = clr_transform(taxa_df)

# ---- Diversity metrics ---------------------------------------------------
def shannon_diversity(counts):
    p = counts.div(counts.sum(axis=1), axis=0)
    return -(p * np.log(p.where(p > 0))).sum(axis=1)

alpha = shannon_diversity(taxa_df)
print("Shannon alpha-diversity by group:")
print(alpha.groupby(metadata["group"]).median())
