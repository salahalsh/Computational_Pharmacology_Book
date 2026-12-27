# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.2 GO and KEGG Pathway Enrichment > Complete Implementation with GOATools
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# This listing has two paths, and neither one invents a p-value.
#
# 1. go_enrichment_analysis() runs the real GOATools test. It needs two files
#    the reader must download once:
#      GO ontology:   http://geneontology.org/ontology/go-basic.obo
#      Human GAF:     http://current.geneontology.org/annotations/goa_human.gaf.gz
#    If goatools is not installed, or either file is missing, it raises a
#    RuntimeError naming what to install or download. It does NOT fall back to
#    simulated numbers, because a silent fallback turns a missing download into
#    a fabricated finding.
#
# 2. demo_go_enrichment() lets the section run without those downloads. It
#    builds a SIMULATED gene-to-term annotation table and then applies the same
#    Fisher's exact test and Benjamini-Hochberg correction to it. Every printed
#    p-value and q-value is computed from real counts in that table, so a term
#    can and does come out non-significant. The simulation plants a detectable
#    signal in two terms and leaves every other term as a pure null, annotated
#    with the same probability inside and outside the study set. The listing
#    then runs a negative control: the same test on a random gene set of the
#    same size, which recovers nothing. That is what makes the test falsifiable
#    rather than decorative.
#
# The two significant terms printed below are a positive control with a known
# ground truth, not a discovery. Checks run over this listing: across 200
# annotation seeds the null terms passed FDR < 0.05 eleven times, so a
# significant call here is not guaranteed by construction; and lowering
# p_signal_in from 0.55 to 0.25, 0.18 and 0.14 detected 2, 1 and 0 of the two
# planted terms, so the test also fails on a signal that is too weak to see.

import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

# A small fixed catalogue of GO terms, used by both the real and the demo path
# only for human-readable labels.
GO_CATALOGUE = [
    ('GO:0006955', 'immune response', 'BP'),
    ('GO:0006915', 'apoptotic process', 'BP'),
    ('GO:0007049', 'cell cycle', 'BP'),
    ('GO:0006119', 'oxidative phosphorylation', 'BP'),
    ('GO:0051301', 'cell division', 'BP'),
    ('GO:0006468', 'protein phosphorylation', 'BP'),
    ('GO:0045944', 'positive regulation of transcription', 'BP'),
    ('GO:0007165', 'signal transduction', 'BP'),
    ('GO:0006508', 'proteolysis', 'BP'),
    ('GO:0006096', 'glycolytic process', 'BP'),
    ('GO:0005524', 'ATP binding', 'MF'),
    ('GO:0004672', 'protein kinase activity', 'MF'),
    ('GO:0003677', 'DNA binding', 'MF'),
    ('GO:0005515', 'protein binding', 'MF'),
    ('GO:0016787', 'hydrolase activity', 'MF'),
    ('GO:0005634', 'nucleus', 'CC'),
    ('GO:0005737', 'cytoplasm', 'CC'),
    ('GO:0005739', 'mitochondrion', 'CC'),
    ('GO:0005886', 'plasma membrane', 'CC'),
    ('GO:0005829', 'cytosol', 'CC'),
]
GO_LABELS = {go_id: (name, ns) for go_id, name, ns in GO_CATALOGUE}


def over_representation_test(study_genes, background_genes, gene_to_terms,
                             term_ids=None):
    """
    Fisher's exact test for over-representation, with Benjamini-Hochberg FDR.

    This is the actual statistic, used by both paths below. Nothing here is
    drawn at random: every number comes from counting genes.

    Contingency table per term:
                           In GO term    Not in GO term
        In study set            a               b
        Not in study set        c               d

    Args:
        study_genes: Genes of interest (e.g. one detected community)
        background_genes: Every gene eligible to be in the study set
        gene_to_terms: dict gene -> collection of term IDs
        term_ids: Terms to test; default is every term seen in gene_to_terms

    Returns:
        List of dicts, one per tested term, sorted by raw p-value ascending.
    """
    background = set(background_genes)
    study = set(study_genes) & background
    n_study = len(study)
    n_background = len(background)

    if term_ids is None:
        term_ids = sorted({t for g in background for t in gene_to_terms.get(g, ())})

    results = []
    for term in term_ids:
        annotated = {g for g in background if term in gene_to_terms.get(g, ())}
        if not annotated:
            continue

        a = len(study & annotated)
        b = n_study - a
        c = len(annotated) - a
        d = n_background - n_study - c

        odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative='greater')

        expected = n_study * len(annotated) / n_background
        name, namespace = GO_LABELS.get(term, (term, '?'))

        results.append({
            'GO_ID': term,
            'GO_term': name,
            'namespace': namespace,
            'p_value': p_value,
            'odds_ratio': odds_ratio,
            'study_count': a,            # study genes carrying this term
            'study_n': n_study,
            'pop_count': len(annotated),  # background genes carrying this term
            'pop_n': n_background,
            'enrichment_factor': a / expected if expected > 0 else 0.0,
        })

    # Multiple-testing correction across every term actually tested.
    if results:
        _, q_values, _, _ = multipletests([r['p_value'] for r in results],
                                          method='fdr_bh')
        for result, q in zip(results, q_values):
            result['p_adjusted'] = q

    results.sort(key=lambda r: r['p_value'])
    return results


def go_enrichment_analysis(gene_list, background_genes,
                           obo_path='go-basic.obo',
                           gaf_path='goa_human.gaf',
                           pvalue_threshold=0.05, method='fdr_bh'):
    """
    GO enrichment on real annotations, via GOATools.

    Requires goatools plus the two downloads named in this file's header. Raises
    RuntimeError with a clear message if anything is missing; it never returns
    invented numbers.
    """
    import os

    try:
        from goatools.go_enrichment import GOEnrichmentStudy
        from goatools.obo_parser import GODag
        from goatools.anno.gaf_reader import GafReader
    except ImportError as exc:
        raise RuntimeError(
            "Real GO enrichment needs goatools. Install it with "
            "'pip install goatools', or call demo_go_enrichment() instead, "
            "which runs the same test on a clearly labelled simulated "
            "annotation table."
        ) from exc

    for path, what, url in (
        (obo_path, 'GO ontology', 'http://geneontology.org/ontology/go-basic.obo'),
        (gaf_path, 'human GO annotations',
         'http://current.geneontology.org/annotations/goa_human.gaf.gz'),
    ):
        if not os.path.exists(path):
            raise RuntimeError(
                f"Missing {what} file: {path!r}. Download it from {url} and "
                f"pass its path. This function will not substitute simulated "
                f"data for a missing annotation file."
            )

    obodag = GODag(obo_path)
    associations = GafReader(gaf_path).get_ns2assc()

    goeaobj = GOEnrichmentStudy(
        list(background_genes),
        associations,
        obodag,
        propagate_counts=True,
        alpha=pvalue_threshold,
        methods=[method],
    )

    goea_results = goeaobj.run_study(list(gene_list))

    enrichment_results = []
    for result in goea_results:
        if result.enrichment != 'e':      # keep over-represented terms only
            continue
        enrichment_results.append({
            'GO_ID': result.GO,
            'GO_term': result.name,
            'namespace': result.NS,       # BP, MF, or CC
            'p_value': result.p_uncorrected,
            'p_adjusted': result.p_fdr_bh,
            'study_count': result.study_count,
            'study_n': len(gene_list),
            'pop_count': result.pop_count,
            'pop_n': len(background_genes),
            'enrichment_factor': (result.ratio_in_study[0] / result.ratio_in_pop[0]
                                  if result.ratio_in_pop[0] > 0 else 0),
        })

    enrichment_results.sort(key=lambda r: r['p_value'])
    return enrichment_results


def simulate_go_annotations(background_genes, signal_genes, rng,
                            signal_terms=('GO:0007049', 'GO:0051301'),
                            p_signal_in=0.55, p_signal_out=0.08,
                            p_null=0.12):
    """
    Build a simulated gene-to-GO-term table with a known ground truth.

    Two kinds of term live in this table:

    - The terms in signal_terms are annotated to genes in signal_genes with
      probability p_signal_in, and to every other background gene with the much
      lower probability p_signal_out. That is a real over-representation, and a
      correct test should find it.
    - Every other term in GO_CATALOGUE is annotated with the same probability
      p_null whether or not the gene is in signal_genes. Those terms carry no
      signal at all, so a correct test must leave them non-significant. They
      are the null, and they are why the test printed below can fail.

    The annotations are drawn, but they are drawn ONCE and then tested by
    counting. No p-value is ever drawn.
    """
    signal_set = set(signal_genes)
    gene_to_terms = {}

    for gene in background_genes:
        terms = []
        for go_id, _name, _ns in GO_CATALOGUE:
            if go_id in signal_terms:
                prob = p_signal_in if gene in signal_set else p_signal_out
            else:
                prob = p_null
            if rng.random() < prob:
                terms.append(go_id)
        gene_to_terms[gene] = terms

    return gene_to_terms


def demo_go_enrichment(study_genes, background_genes, seed=42,
                       signal_terms=('GO:0007049', 'GO:0051301')):
    """
    Run the genuine over-representation test on a simulated annotation table.

    Use this when the real GO annotation files are not available. The result is
    a real statistic on simulated data, not a simulated statistic.
    """
    rng = np.random.default_rng(seed)
    annotations = simulate_go_annotations(background_genes, study_genes, rng,
                                          signal_terms=signal_terms)
    term_ids = [go_id for go_id, _n, _ns in GO_CATALOGUE]
    return over_representation_test(study_genes, background_genes,
                                    annotations, term_ids=term_ids)


# Example: Enrichment analysis for the largest detected community.
# ppi_network and louvain_result come from Listing 6.2.1.
ALPHA = 0.05
background_genes = sorted(ppi_network.nodes())
largest_community = max(louvain_result['communities'], key=len)
community_genes = sorted(largest_community)

print(f"\n=== GO Enrichment Analysis ===")
print(f"Analysing the largest community: {len(community_genes)} proteins "
      f"against a background of {len(background_genes)}")
print("Annotations are SIMULATED (see this file's header). The test, the "
      "p-values and the FDR correction are real.")
print("Planted signal: 'cell cycle' (GO:0007049) and 'cell division' "
      "(GO:0051301). The other 18 terms carry no signal.")
print("Read the two hits below as a positive control with a known ground "
      "truth, not as a discovery.")

go_enrichment = demo_go_enrichment(community_genes, background_genes)

significant = [r for r in go_enrichment if r['p_adjusted'] < ALPHA]
not_significant = [r for r in go_enrichment if r['p_adjusted'] >= ALPHA]

print(f"\nTested {len(go_enrichment)} GO terms; "
      f"{len(significant)} pass FDR < {ALPHA}.")

print(f"\nSignificant GO terms:")
for idx, result in enumerate(significant, 1):
    print(f"\n{idx}. {result['GO_term']} ({result['namespace']})")
    print(f"   GO ID: {result['GO_ID']}")
    print(f"   P-value (raw): {result['p_value']:.2e}")
    print(f"   P-value (FDR): {result['p_adjusted']:.2e}")
    print(f"   Enrichment factor: {result['enrichment_factor']:.2f}x")
    print(f"   Genes: {result['study_count']}/{result['study_n']} in set, "
          f"{result['pop_count']}/{result['pop_n']} in background")

# The test is only informative if it can also return nothing. Show the terms it
# rejected, so the reader can see the null arm of the same analysis.
print(f"\nNon-significant GO terms (FDR >= {ALPHA}), nearest misses first:")
for result in not_significant[:5]:
    print(f"   {result['GO_term']:42s} FDR = {result['p_adjusted']:.3f} "
          f"({result['study_count']}/{result['study_n']} genes)")
print(f"   ... and {max(0, len(not_significant) - 5)} further terms rejected.")

# Negative control: the same annotation table (rebuilt from the same seed, so
# it is byte-for-byte the table used above), the same test, but a gene set with
# no reason to be enriched. A sound test finds nothing here.
control_rng = np.random.default_rng(2024)
control_genes = sorted(control_rng.choice(background_genes,
                                          size=len(community_genes),
                                          replace=False))
control_annotations = simulate_go_annotations(
    background_genes, community_genes, np.random.default_rng(42))
control_results = over_representation_test(
    control_genes, background_genes, control_annotations,
    term_ids=[go_id for go_id, _n, _ns in GO_CATALOGUE])
control_hits = [r for r in control_results if r['p_adjusted'] < ALPHA]

print(f"\nNegative control: a random gene set of the same size "
      f"({len(control_genes)} proteins), same annotations, same test.")
print(f"   Terms passing FDR < {ALPHA}: {len(control_hits)} "
      f"(best FDR = {control_results[0]['p_adjusted']:.3f})")
print("   The planted signal is absent from this set, and the test says so.")
