# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.5 Lipidomics and Lipid-Network Dysregulation in MAFLD > 12.5.2 Lipidomic Technologies and Data Structure
# Source file: chapter_12_section_5_lipidomics_lipid_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

def simulate_lipidomics(n_healthy=40, n_mash=40, seed=12):
    rng = np.random.default_rng(seed)
    # ---- Define species with structural annotation -----------------------
    dnl      = [f"TAG({c}:{d})" for c, d in [(48,1),(50,1),(50,2),(52,2),(52,1)]] \
             + [f"DAG({c}:{d})" for c, d in [(32,0),(34,1),(36,1)]] + ["FA(16:0)","FA(16:1)","FA(18:0)"]
    cer      = [f"Cer(d18:1/{a}:0)" for a in [16,18,24]] + [f"SM(d18:1/{a}:0)" for a in [16,18]]
    pufa     = [f"PC(16:0/{a})" for a in ["18:2","20:4","22:6"]] \
             + [f"PE(18:0/{a})" for a in ["20:4","22:6"]] + ["FA(18:2)"]
    species  = dnl + cer + pufa
    def annot(sp):
        cls = sp.split("(")[0]
        body = sp[sp.find("(")+1:sp.find(")")]
        if "/" in body:                      # e.g. d18:1/16:0 or 16:0/18:2
            chains = body.replace("d","").split("/")
            carbons = sum(int(c.split(":")[0]) for c in chains)
            db = sum(int(c.split(":")[1]) for c in chains)
        else:                                # sum composition e.g. 52:2
            carbons, db = (int(x) for x in body.split(":"))
        return cls, carbons, db
    annotation = pd.DataFrame({sp: annot(sp) for sp in species},
                              index=["class","carbons","db"]).T
    annotation[["carbons","db"]] = annotation[["carbons","db"]].astype(int)

    # ---- Latent module factors (shared enzymatic drivers) ----------------
    n = n_healthy + n_mash
    group = np.array(["Healthy"]*n_healthy + ["MASH"]*n_mash)
    disease = (group == "MASH").astype(float)
    f_dnl  = rng.normal(0,1,n) + 1.3*disease      # DNL/storage up in MASH
    f_cer  = rng.normal(0,1,n) + 1.0*disease      # ceramide up in MASH
    f_pufa = rng.normal(0,1,n) - 1.1*disease      # PUFA down in MASH
    # PNPLA3 genotype amplifies saturated storage module
    pnpla3 = rng.choice(["CC","CG_GG"], size=n, p=[0.5,0.5])
    f_dnl += 0.7*(pnpla3=="CG_GG")

    loadings = {**{s:("dnl",rng.uniform(0.8,1.2)) for s in dnl},
                **{s:("cer",rng.uniform(0.8,1.2)) for s in cer},
                **{s:("pufa",rng.uniform(0.8,1.2)) for s in pufa}}
    F = {"dnl":f_dnl, "cer":f_cer, "pufa":f_pufa}
    base = {"TAG":18,"DAG":15,"FA":16,"Cer":12,"SM":14,"PC":17,"PE":16}
    data = {}
    for sp,(mod,load) in loadings.items():
        signal = base[annotation.loc[sp,"class"]] + load*F[mod]
        data[sp] = np.power(2.0, signal + rng.normal(0,0.35,n))   # linear intensity
    intensities = pd.DataFrame(data, index=[f"S{i:03d}" for i in range(n)])
    intensities *= rng.uniform(0.7,1.4,size=(n,1))               # dilution effect
    # inject missingness in low-abundance species
    for sp in intensities.columns:
        mask = rng.random(n) < 0.05
        intensities.loc[intensities.index[mask], sp] = np.nan
    fib = np.clip(np.round(1.5*disease + 0.4*f_cer + rng.normal(0,0.6,n)),0,4)
    metadata = pd.DataFrame({"group":group,"fibrosis_stage":fib.astype(int),
                             "PNPLA3":pnpla3}, index=intensities.index)
    return intensities, annotation, metadata

# Usage: drop-in replacement for the three read_csv calls above
intensities, annotation, metadata = simulate_lipidomics()
