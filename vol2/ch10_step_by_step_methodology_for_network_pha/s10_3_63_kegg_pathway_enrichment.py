# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.2 Step 6: Pathway Enrichment Analysis > 6.3 KEGG Pathway Enrichment
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

kegg_results = pd.DataFrame([
    {
        'pathway': 'Insulin signaling pathway',
        'kegg_id': 'hsa04910',
        'p_value': 8.7e-11,
        'adj_p_value': 2.1e-9,
        'combined_score': 245.3,
        'overlap': '7/137',
        'genes': 'INSR;IRS1;PIK3CA;AKT1;MTOR;PPARG;PRKAA1'
    },
    {
        'pathway': 'PI3K-Akt signaling pathway',
        'kegg_id': 'hsa04151',
        'p_value': 3.2e-8,
        'adj_p_value': 4.5e-7,
        'combined_score': 189.7,
        'overlap': '8/354',
        'genes': 'INSR;IRS1;PIK3CA;AKT1;MTOR;BCL2;IL6;TNF'
    },
    {
        'pathway': 'AMPK signaling pathway',
        'kegg_id': 'hsa04152',
        'p_value': 1.5e-7,
        'adj_p_value': 1.8e-6,
        'combined_score': 167.2,
        'overlap': '5/120',
        'genes': 'PRKAA1;IRS1;MTOR;PPARG;PIK3CA'
    }
])

print("\n🗺️ KEGG Pathway Enrichment:")
print(kegg_results[kegg_results['adj_p_value'] < 0.01])

# Interpretation:
# 1. Insulin signaling (p=2.1e-9) - Most significant
# 2. PI3K-Akt pathway (p=4.5e-7) - Downstream of insulin
# 3. AMPK pathway (p=1.8e-6) - Energy sensing

# Conclusion: Drug targets converge on metabolic signaling network
