# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.2 Step 6: Pathway Enrichment Analysis > 6.2 g:Profiler Tutorial (Recommended)
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Simulated g:Profiler results
import pandas as pd

go_enrichment_results = pd.DataFrame([
    {
        'source': 'GO:BP',
        'term_name': 'insulin receptor signaling pathway',
        'term_id': 'GO:0008286',
        'p_value': 2.3e-12,
        'fdr': 4.5e-10,
        'intersection': '8/10',  # 8 of your 10 genes
        'term_size': 147,  # Total genes annotated to this term
        'genes': 'INSR, IRS1, PIK3CA, AKT1, MTOR, PPARG, PRKAA1, TNF'
    },
    {
        'source': 'GO:BP',
        'term_name': 'regulation of glucose metabolic process',
        'term_id': 'GO:0010906',
        'p_value': 5.1e-9,
        'fdr': 7.8e-7,
        'intersection': '6/10',
        'term_size': 98,
        'genes': 'INSR, IRS1, PRKAA1, PPARG, MTOR, AKT1'
    },
    {
        'source': 'GO:MF',
        'term_name': 'protein serine/threonine kinase activity',
        'term_id': 'GO:0004674',
        'p_value': 1.2e-7,
        'fdr': 1.5e-5,
        'intersection': '5/10',
        'term_size': 312,
        'genes': 'PRKAA1, AKT1, MTOR, PIK3CA, TNF'
    },
    {
        'source': 'KEGG',
        'term_name': 'Insulin signaling pathway',
        'term_id': 'KEGG:04910',
        'p_value': 8.7e-11,
        'fdr': 2.1e-9,
        'intersection': '7/10',
        'term_size': 137,
        'genes': 'INSR, IRS1, PIK3CA, AKT1, MTOR, PPARG, PRKAA1'
    }
])

print("📊 GO Enrichment Results (FDR < 0.01):")
print(go_enrichment_results[go_enrichment_results['fdr'] < 0.01])

# Interpretation:
# Top hit: "insulin receptor signaling pathway" (FDR = 4.5e-10)
# → Highly significant enrichment
# → 8 out of 10 hub genes involved in insulin signaling
# → Validates hypothesis that drug affects glucose metabolism
