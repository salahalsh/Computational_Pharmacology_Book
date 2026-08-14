# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.3 Step 3: Disease Target Collection > 3.3 GeneCards
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
Breast Cancer - Associated Genes (MalaCards)
"""

breast_cancer_genes = {
    'disease': 'Breast Cancer',
    'genes': [
        {'gene': 'BRCA1', 'relevance_score': 52.41, 'category': 'Tumor suppressor'},
        {'gene': 'BRCA2', 'relevance_score': 51.89, 'category': 'Tumor suppressor'},
        {'gene': 'TP53', 'relevance_score': 42.76, 'category': 'Tumor suppressor'},
        {'gene': 'ERBB2', 'relevance_score': 38.92, 'category': 'Oncogene'},
        {'gene': 'ESR1', 'relevance_score': 35.44, 'category': 'Hormone receptor'},
        # Scores are proprietary GeneCards relevance scores
    ]
}
