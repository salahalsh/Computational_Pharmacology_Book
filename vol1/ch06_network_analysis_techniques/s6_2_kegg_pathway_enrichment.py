# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.2 GO and KEGG Pathway Enrichment > KEGG Pathway Enrichment
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# As in Listing 6.2.5, this listing has two paths and neither one invents a
# p-value.
#
# 1. kegg_enrichment_analysis() runs the real test. It needs a gene-to-pathway
#    mapping fetched from the KEGG REST API through bioservices
#    ('pip install bioservices'), or a cached TSV of the same mapping. If
#    bioservices is missing and no cache file is given, it raises a RuntimeError
#    naming what to install. It does NOT fall back to simulated numbers.
#    KEGG is free for academic use; commercial use needs a licence from
#    Kanehisa Laboratories (https://www.kegg.jp/kegg/legal.html).
#
# 2. demo_kegg_enrichment() runs the SAME Fisher's exact test and
#    Benjamini-Hochberg correction on a simulated pathway-membership table.
#    Two pathways carry a planted, detectable signal; the other thirteen are a
#    pure null, assigned with the same probability inside and outside the study
#    set. Every printed p-value and q-value is computed by counting genes, so
#    the test can fail, and for the thirteen null pathways it does. Read the
#    two hits as a positive control with a known ground truth, not as a
#    discovery.

import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

# KEGG pathway IDs, names and categories as published by Kanehisa Laboratories
# (https://www.kegg.jp/kegg/pathway.html); used here only for labelling.
KEGG_CATALOGUE = [
    ('hsa04010', 'MAPK signaling pathway', 'Signal Transduction'),
    ('hsa04151', 'PI3K-Akt signaling pathway', 'Signal Transduction'),
    ('hsa04064', 'NF-kappa B signaling pathway', 'Signal Transduction'),
    ('hsa04068', 'FoxO signaling pathway', 'Signal Transduction'),
    ('hsa04210', 'Apoptosis', 'Cell Growth and Death'),
    ('hsa04110', 'Cell cycle', 'Cell Growth and Death'),
    ('hsa04115', 'p53 signaling pathway', 'Cell Growth and Death'),
    ('hsa05200', 'Pathways in cancer', 'Human Diseases'),
    ('hsa05418', 'Fluid shear stress and atherosclerosis', 'Human Diseases'),
    ('hsa04668', 'TNF signaling pathway', 'Signal Transduction'),
    ('hsa04066', 'HIF-1 signaling pathway', 'Signal Transduction'),
    ('hsa04015', 'Rap1 signaling pathway', 'Signal Transduction'),
    ('hsa04014', 'Ras signaling pathway', 'Signal Transduction'),
    ('hsa04071', 'Sphingolipid signaling pathway', 'Signal Transduction'),
    ('hsa04520', 'Adherens junction', 'Cellular Community'),
]
KEGG_LABELS = {pid: (name, cat) for pid, name, cat in KEGG_CATALOGUE}


def pathway_over_representation_test(study_genes, background_genes,
                                     gene_to_pathways, pathway_ids=None):
    """
    Fisher's exact test per pathway, with Benjamini-Hochberg FDR.

    Identical in form to the GO test in Listing 6.2.5. Every number comes from
    counting genes in a contingency table; nothing is drawn at random.

                            In pathway    Not in pathway
        In study set             a              b
        Not in study set         c              d
    """
    background = set(background_genes)
    study = set(study_genes) & background
    n_study = len(study)
    n_background = len(background)

    if pathway_ids is None:
        pathway_ids = sorted({p for g in background
                              for p in gene_to_pathways.get(g, ())})

    results = []
    for pathway in pathway_ids:
        members = {g for g in background if pathway in gene_to_pathways.get(g, ())}
        if not members:
            continue

        a = len(study & members)
        b = n_study - a
        c = len(members) - a
        d = n_background - n_study - c

        odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative='greater')

        expected = n_study * len(members) / n_background
        name, category = KEGG_LABELS.get(pathway, (pathway, '?'))

        results.append({
            'pathway_id': pathway,
            'pathway_name': name,
            'category': category,
            'p_value': p_value,
            'odds_ratio': odds_ratio,
            'gene_count': a,               # study genes on this pathway
            'total_genes': n_study,
            'pathway_size': len(members),  # background genes on this pathway
            'background_n': n_background,
            'enrichment_score': a / expected if expected > 0 else 0.0,
        })

    if results:
        _, q_values, _, _ = multipletests([r['p_value'] for r in results],
                                          method='fdr_bh')
        for result, q in zip(results, q_values):
            result['p_adjusted'] = q

    results.sort(key=lambda r: r['p_value'])
    return results


def load_kegg_gene_sets(organism='hsa', cache_tsv=None):
    """
    Fetch the gene-to-pathway mapping KEGG enrichment needs.

    Either reads a cached TSV ('pathway_id<TAB>gene_symbol' per line) or queries
    the KEGG REST API through bioservices. Raises RuntimeError with a clear
    message when neither is available.
    """
    import os

    if cache_tsv and os.path.exists(cache_tsv):
        gene_to_pathways = {}
        with open(cache_tsv, encoding='utf-8') as handle:
            for line in handle:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                pathway_id, gene = line.split('\t')[:2]
                gene_to_pathways.setdefault(gene, []).append(pathway_id)
        return gene_to_pathways

    try:
        from bioservices import KEGG
    except ImportError as exc:
        raise RuntimeError(
            "Real KEGG enrichment needs a gene-to-pathway mapping. Either "
            "install bioservices ('pip install bioservices') so it can be "
            "fetched from the KEGG REST API, or pass cache_tsv pointing at a "
            "'pathway_id<TAB>gene_symbol' file. Alternatively call "
            "demo_kegg_enrichment(), which runs the same test on a clearly "
            "labelled simulated pathway table. No simulated data is "
            "substituted here."
        ) from exc

    kegg = KEGG()
    kegg.organism = organism
    gene_to_pathways = {}
    for pathway_id in kegg.pathwayIds:
        entry = kegg.parse(kegg.get(pathway_id))
        for gene in (entry.get('GENE') or {}):
            symbol = str(gene).split(';')[0].strip()
            gene_to_pathways.setdefault(symbol, []).append(
                pathway_id.replace('path:', ''))
    return gene_to_pathways


def kegg_enrichment_analysis(gene_list, background_genes, organism='hsa',
                             cache_tsv=None):
    """
    KEGG pathway enrichment on real pathway memberships.

    Fails loudly rather than returning invented numbers; see load_kegg_gene_sets.
    """
    gene_to_pathways = load_kegg_gene_sets(organism=organism,
                                           cache_tsv=cache_tsv)
    return pathway_over_representation_test(gene_list, background_genes,
                                            gene_to_pathways)


def simulate_kegg_pathway_membership(background_genes, signal_genes, rng,
                                     signal_pathways=('hsa04110', 'hsa04210'),
                                     p_signal_in=0.50, p_signal_out=0.08,
                                     p_null=0.12):
    """
    Build a simulated gene-to-pathway table with a known ground truth.

    The pathways in signal_pathways take genes from signal_genes with
    probability p_signal_in and other genes with probability p_signal_out, a
    real over-representation the test should recover. Every other pathway takes
    genes with probability p_null regardless of membership, so it carries no
    signal and must come out non-significant. Memberships are drawn once; the
    statistics are then computed by counting.
    """
    signal_set = set(signal_genes)
    gene_to_pathways = {}

    for gene in background_genes:
        pathways = []
        for pathway_id, _name, _cat in KEGG_CATALOGUE:
            if pathway_id in signal_pathways:
                prob = p_signal_in if gene in signal_set else p_signal_out
            else:
                prob = p_null
            if rng.random() < prob:
                pathways.append(pathway_id)
        gene_to_pathways[gene] = pathways

    return gene_to_pathways


def demo_kegg_enrichment(study_genes, background_genes, seed=42,
                         signal_pathways=('hsa04110', 'hsa04210')):
    """
    Run the genuine over-representation test on a simulated pathway table.

    A real statistic on simulated data, not a simulated statistic.
    """
    rng = np.random.default_rng(seed)
    membership = simulate_kegg_pathway_membership(
        background_genes, study_genes, rng, signal_pathways=signal_pathways)
    pathway_ids = [pid for pid, _n, _c in KEGG_CATALOGUE]
    return pathway_over_representation_test(study_genes, background_genes,
                                            membership,
                                            pathway_ids=pathway_ids)


# KEGG enrichment for the largest community.
# community_genes, background_genes and ALPHA come from Listing 6.2.5.
print(f"\n=== KEGG Pathway Enrichment ===")
print(f"Analysing {len(community_genes)} proteins against a background of "
      f"{len(background_genes)}")
print("Pathway memberships are SIMULATED (see this file's header). The test, "
      "the p-values and the FDR correction are real.")
print("Planted signal: 'Cell cycle' (hsa04110) and 'Apoptosis' (hsa04210). "
      "The other 13 pathways carry no signal.")
print("Read the two hits below as a positive control with a known ground "
      "truth, not as a discovery.")

kegg_enrichment = demo_kegg_enrichment(community_genes, background_genes)

kegg_significant = [r for r in kegg_enrichment if r['p_adjusted'] < ALPHA]
kegg_rejected = [r for r in kegg_enrichment if r['p_adjusted'] >= ALPHA]

print(f"\nTested {len(kegg_enrichment)} pathways; "
      f"{len(kegg_significant)} pass FDR < {ALPHA}.")

print(f"\nSignificant pathways:")
for idx, result in enumerate(kegg_significant, 1):
    print(f"\n{idx}. {result['pathway_name']}")
    print(f"   Pathway ID: {result['pathway_id']}")
    print(f"   Category: {result['category']}")
    print(f"   P-value (raw): {result['p_value']:.2e}")
    print(f"   P-value (FDR): {result['p_adjusted']:.2e}")
    print(f"   Enrichment score: {result['enrichment_score']:.2f}x")
    print(f"   Genes: {result['gene_count']}/{result['total_genes']} in set, "
          f"{result['pathway_size']}/{result['background_n']} in background")

print(f"\nNon-significant pathways (FDR >= {ALPHA}), nearest misses first:")
for result in kegg_rejected[:5]:
    print(f"   {result['pathway_name']:42s} FDR = {result['p_adjusted']:.3f} "
          f"({result['gene_count']}/{result['total_genes']} genes)")
print(f"   ... and {max(0, len(kegg_rejected) - 5)} further pathways rejected.")
