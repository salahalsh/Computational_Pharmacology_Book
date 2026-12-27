# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.6 The Gut Microbiome-Liver Axis as a Multi-Kingdom Network > 12.6.3 Measuring the Microbiome: Data Types and Statistical Peculiarities
# Source file: chapter_12_section_6_gut_microbiome_liver_axis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Runs standalone. Requires: numpy, pandas. The one generator is seeded
# (seed=7 by default), so every number printed here is reproducible.
#
# Two things this file now does that the first published version did not:
#
# 1. The simulated counts are COMPOSITIONAL. Section 12.6.3 teaches that
#    sequencing returns relative abundances on a simplex, not absolute loads,
#    and that correlating those relative abundances manufactures negative
#    associations. The earlier version drew each taxon's count independently,
#    so the library size floated (565 to 1154 reads per sample) and the data
#    were not compositional at all. The lesson the section had just explained
#    could not be seen in the output. Counts are now drawn from a multinomial
#    at a per-sample sequencing depth, which is how a 16S or shotgun run
#    actually behaves, and the demonstration block at the bottom shows the
#    artifact and shows CLR removing it.
#
# 2. Metabolite values are NON-NEGATIVE concentrations. The earlier version
#    built them as sums of centered latent factors, so cholic acid came out
#    negative in all 90 samples and trimethylamine N-oxide in 34 of them. A
#    downstream listing then hid that with .abs(). Concentrations are now
#    modelled on a log2 scale and exponentiated, so they are positive by
#    construction and the ratio in section 12.6.6 means what it says.

import numpy as np
import pandas as pd


def simulate_microbiome_multiomics(n_healthy=45, n_mash=45, seed=7,
                                   depth_range=(20000, 60000)):
    """Synthesize a coupled taxa x metabolite x host dataset with a
    dysbiosis signature (Proteobacteria up, SCFA-producers & SCFAs down,
    secondary bile acids & LPS up in MASH).

    Returns (counts, metabolites, host, metadata, truth). `counts` are
    compositional read counts; `truth` carries the absolute abundances and the
    generative effect sizes so the teaching blocks can check their answers
    against the model that produced the data.
    """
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
    samples = [f"S{i:03d}" for i in range(n)]

    # ---- 1. Absolute abundances (cells per gram, log2 scale) -------------
    # Latent dysbiosis axis raises pathobionts, lowers SCFA producers.
    dys = disease + rng.normal(0, 0.5, n)
    # Effect sizes are illustrative log2 shifts per unit of the dysbiosis
    # axis, chosen to match the direction and rough magnitude reported for
    # MASH stool cohorts (see the references of section 12.6).
    tax_effect = {"Faecalibacterium":-1.2,"Roseburia":-1.0,"Bacteroides":-0.3,
                  "Prevotella":-0.4,"Akkermansia":-0.8,"Escherichia_Shigella":+1.3,
                  "Klebsiella":+1.1,"Clostridium_XIVa":+0.6,"Lactobacillus":-0.5,
                  "Bilophila":+0.7}
    log2_absolute = {}
    for t in taxa:
        log2_absolute[t] = 6 + tax_effect[t]*dys + rng.normal(0, 0.4, n)
    log2_absolute = pd.DataFrame(log2_absolute, index=samples)
    absolute = np.power(2.0, log2_absolute)          # positive cell counts

    # ---- 2. Sequencing: absolute loads -> compositional read counts ------
    # A run reports a fixed number of reads per sample, so the observed table
    # carries only the RATIOS between taxa. Two samples with very different
    # total bacterial loads can yield identical count profiles. This is the
    # constant-sum constraint that makes the data compositional.
    proportions = absolute.div(absolute.sum(axis=1), axis=0)
    depth = rng.integers(depth_range[0], depth_range[1], size=n)
    counts = np.vstack([rng.multinomial(d, p)
                        for d, p in zip(depth, proportions.values)])
    taxa_df = pd.DataFrame(counts, index=samples, columns=taxa)

    # ---- 3. Metabolites, as concentrations that cannot go negative -------
    # Producer activity is read off the OBSERVED composition, which is all a
    # real study has. Centering keeps the effects interpretable as log2 shifts
    # around each metabolite's baseline.
    def centered(series):
        return series - series.mean()
    obs = taxa_df.div(taxa_df.sum(axis=1), axis=0)   # relative abundances
    scfa_producers = centered(np.log2(obs[["Faecalibacterium","Roseburia"]]).mean(axis=1))
    dehydroxylators = centered(np.log2(obs["Clostridium_XIVa"]))
    gram_neg = centered(np.log2(obs[["Escherichia_Shigella","Klebsiella"]]).mean(axis=1))
    klebsiella = centered(np.log2(obs["Klebsiella"]))
    lactobacillus = centered(np.log2(obs["Lactobacillus"]))

    # Baselines are arbitrary units on a log2 scale; only the shifts matter.
    log2_met = pd.DataFrame(index=taxa_df.index)
    log2_met["butyrate"]  = 6.0 + 1.0*scfa_producers + rng.normal(0,0.3,n)
    log2_met["propionate"]= 5.5 + 0.8*scfa_producers + rng.normal(0,0.3,n)
    log2_met["acetate"]   = 7.0 + 0.6*scfa_producers + rng.normal(0,0.3,n)
    log2_met["DCA"]       = 4.0 + 0.9*dehydroxylators + 0.4*disease + rng.normal(0,0.3,n)
    log2_met["LCA"]       = 3.5 + 0.8*dehydroxylators + 0.4*disease + rng.normal(0,0.3,n)
    log2_met["CA"]        = 4.5 - 0.5*dehydroxylators + rng.normal(0,0.3,n)  # primary BA consumed
    log2_met["LPS"]       = 5.0 + 1.0*gram_neg + rng.normal(0,0.3,n)
    log2_met["TMAO"]      = 3.0 + 0.5*disease + rng.normal(0,0.4,n)
    log2_met["ethanol"]   = 2.5 + 0.7*klebsiella + rng.normal(0,0.3,n)
    log2_met["indole_3_propionate"] = 3.0 + 0.8*lactobacillus + rng.normal(0,0.3,n)
    met = np.power(2.0, log2_met[metabolites])       # concentrations, all > 0
    assert (met > 0).all().all(), "metabolite concentrations must be positive"

    # ---- 4. Host readouts ------------------------------------------------
    # Receptor-level signalling tracks log concentration, so the host layer is
    # driven by log2_met rather than by the raw concentrations.
    hostd = pd.DataFrame(index=taxa_df.index)
    hostd["FXR_target_FGF19"] = (0.9*centered(log2_met["DCA"])
                                 + 0.6*centered(log2_met["LCA"]) + rng.normal(0,0.3,n))
    hostd["CYP7A1"] = -0.8*hostd["FXR_target_FGF19"] + rng.normal(0,0.3,n)   # FXR feedback
    hostd["TLR4_inflammation"] = (0.9*centered(log2_met["LPS"]) + 0.3*disease
                                  + rng.normal(0,0.3,n))
    # Driven by microbial ethanol, which rises with Klebsiella and so rises
    # with disease. The first version drove this node from acetate (0.5) plus
    # disease (0.5); acetate FALLS in MASH, the two terms cancelled, and the
    # node ended up with no detectable association with any metabolite. It
    # then vanished from the network of section 12.6.4 without a word. See
    # Zhu et al. 2013 (Hepatology) on endogenous-alcohol-producing Klebsiella
    # and hepatic lipogenesis for the direction used here.
    hostd["SREBP1c_lipogenesis"] = (0.8*centered(log2_met["ethanol"]) + 0.4*disease
                                    + rng.normal(0,0.3,n))
    hostd["tight_junction_ZO1"] = (0.8*centered(log2_met["butyrate"]) - 0.5*disease
                                   + rng.normal(0,0.3,n))
    hostd = hostd[host]

    meta = pd.DataFrame({"group": ["Healthy"]*n_healthy + ["MASH"]*n_mash},
                        index=taxa_df.index)
    truth = {"absolute": absolute, "log2_absolute": log2_absolute,
             "tax_effect": pd.Series(tax_effect), "depth": pd.Series(depth, index=samples),
             "disease": pd.Series(disease, index=samples)}
    return taxa_df, met, hostd, meta, truth

taxa_df, metab_df, host_df, metadata, truth = simulate_microbiome_multiomics()
print(f"Read counts: {taxa_df.shape[0]} samples x {taxa_df.shape[1]} taxa; "
      f"library size {taxa_df.sum(axis=1).min()} to {taxa_df.sum(axis=1).max()} reads")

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
print("\nShannon alpha-diversity by group:")
print(alpha.groupby(metadata["group"]).median())

# ---- The compositional artifact, and what CLR does to it -----------------
# The point of section 12.6.3, shown rather than asserted. Because the
# generative model is known, each taxon's TRUE absolute log2 change between
# groups can be compared with what relative abundance reports and with what
# CLR reports.
def group_shift(frame, groups, case="MASH", control="Healthy"):
    """Mean difference between groups, column by column."""
    return (frame.loc[groups == case].mean() - frame.loc[groups == control].mean())

groups = metadata["group"]
log2_rel = np.log2(taxa_df.div(taxa_df.sum(axis=1), axis=0) + 1e-9)
artifact = pd.DataFrame({
    "true_log2_change":     group_shift(truth["log2_absolute"], groups),
    "relative_log2_change": group_shift(log2_rel, groups),
    "clr_change":           group_shift(taxa_clr, groups),
})
artifact["relative_error"] = (artifact["relative_log2_change"]
                              - artifact["true_log2_change"])
print("\nCompositional artifact: true absolute change vs what each "
      "representation reports")
print(artifact.round(2).to_string())
print(f"\nEvery taxon's relative-abundance change is off by about "
      f"{artifact['relative_error'].mean():+.2f} log2 units, the same offset "
      f"for all ten.")
print("That offset is the change in total bacterial load, which closure "
      "removes from the data.")
print("Relative abundance therefore reports change RELATIVE to the rest of "
      "the community, never")
print("absolute change, and a taxon that did not move at all still appears to "
      "move whenever")
print("others do. No transform recovers the absolute scale from a closed "
      "table; that needs a")
print("spike-in or a qPCR total. What CLR buys is a coordinate system in "
      "which the ratios are")
print("undistorted, which is what correlation and network methods need.")

# ---- Why closure also invents associations -------------------------------
# A second, controlled experiment, because the artifact is easiest to see
# where the truth is known to be nothing. Ten taxa vary INDEPENDENTLY in
# absolute terms; one of them blooms across a wide range, as Escherichia or
# Klebsiella does in dysbiosis. Sequencing closes the table. Nothing about
# the underlying biology has changed.
def closure_demo(n=90, k=10, seed=7, depth_range=(20000, 60000)):
    rng = np.random.default_rng(seed)
    log2_abs = rng.normal(0, 0.4, (n, k))
    log2_abs[:, 0] = rng.normal(0, 2.5, n)           # the bloom taxon
    log2_abs += np.array([10.0] + [8.0]*(k - 1))     # bloom is also the most abundant
    names = ["Bloom"] + [f"Taxon{i}" for i in range(1, k)]
    absolute = pd.DataFrame(np.power(2.0, log2_abs), columns=names)
    proportions = absolute.div(absolute.sum(axis=1), axis=0)
    depth = rng.integers(depth_range[0], depth_range[1], size=n)
    counts = pd.DataFrame(np.vstack([rng.multinomial(d, p) for d, p
                                     in zip(depth, proportions.values)]),
                          columns=names)
    return absolute, counts

abs_demo, counts_demo = closure_demo()
rel_demo = np.log2((counts_demo + 0.5).div((counts_demo + 0.5).sum(axis=1), axis=0))
clr_demo = clr_transform(counts_demo)
rest = [c for c in abs_demo.columns if c != "Bloom"]

print("\nAssociations that exist only because the table was closed "
      "(absolute truth: independent):")
print(f"{'representation':<22}{'bloom vs the rest':>20}{'among the rest':>18}")
for label, frame in [("absolute abundance", np.log2(abs_demo)),
                     ("relative abundance", rel_demo),
                     ("CLR", clr_demo)]:
    c = frame.corr(method="spearman")
    bloom_vs_rest = c.loc["Bloom", rest].mean()
    among = c.loc[rest, rest].values
    among = among[~np.eye(len(rest), dtype=bool)].mean()
    print(f"{label:<22}{bloom_vs_rest:>+20.3f}{among:>+18.3f}")
print("Relative abundance reports a strong negative association between the "
      "bloom and everything")
print("else, and a strong positive one among the rest, from data built with "
      "no association at")
print("all. CLR shrinks both toward zero but does not abolish them: with only "
      "ten parts the")
print("geometric mean is itself dragged by the bloom. That residue is why "
      "section 12.6.4 also")
print("names SparCC and proportionality, and why every edge there is computed "
      "on CLR values")
print("rather than on raw proportions.")
