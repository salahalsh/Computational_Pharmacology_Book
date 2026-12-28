# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 1: Traditional Chinese Medicine Formula > Step 6: Pathway Enrichment (10.3)
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def tcm_pathway_enrichment(top_hubs):
    """
    Enrichment analysis for top hub targets
    """
    # Simulate pathway enrichment (use g:Profiler or Enrichr in practice)
    hub_genes = top_hubs['Target'].tolist()
    
    enrichment_results = [
        {'Pathway': 'Insulin signaling pathway', 'p_value': 1.2e-8, 'Genes': 'INSR, IRS1, AKT1, PRKAA1', 'Count': 4},
        {'Pathway': 'AMPK signaling pathway', 'p_value': 3.4e-7, 'Genes': 'PRKAA1, AKT1, PPARG', 'Count': 3},
        {'Pathway': 'Type II diabetes mellitus', 'p_value': 5.6e-6, 'Genes': 'INSR, GCK, PRKAA1', 'Count': 3},
        {'Pathway': 'PI3K-Akt signaling', 'p_value': 2.1e-5, 'Genes': 'INSR, IRS1, PIK3CA, AKT1', 'Count': 4},
        {'Pathway': 'Glucagon signaling', 'p_value': 8.9e-5, 'Genes': 'PRKAA1, GCK', 'Count': 2},
    ]
    
    enrichment_df = pd.DataFrame(enrichment_results)
    
    # FDR correction
    from statsmodels.stats.multitest import multipletests
    _, enrichment_df['p_adjusted'], _, _ = multipletests(enrichment_df['p_value'], method='fdr_bh')
    
    print("✅ Pathway Enrichment Analysis")
    print(f"\nTop Enriched Pathways (FDR < 0.05):")
    print(enrichment_df[enrichment_df['p_adjusted'] < 0.05].to_string(index=False))
    
    return enrichment_df

enrichment_df = tcm_pathway_enrichment(top_hubs)
