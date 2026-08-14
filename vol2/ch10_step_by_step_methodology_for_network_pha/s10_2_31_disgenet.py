# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.3 Step 3: Disease Target Collection > 3.1 DisGeNET
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
Type 2 Diabetes Mellitus - Top Associated Genes (DisGeNET)
"""

t2dm_genes = [
    {'gene': 'INS', 'gene_id': 3630, 'score': 0.91, 'evidence': 'GWAS, Literature', 'pmids': 2500},
    {'gene': 'PPARG', 'gene_id': 5468, 'score': 0.87, 'evidence': 'GWAS, Literature', 'pmids': 1800},
    {'gene': 'TCF7L2', 'gene_id': 6934, 'score': 0.85, 'evidence': 'GWAS', 'pmids': 1200},
    {'gene': 'KCNJ11', 'gene_id': 3767, 'score': 0.82, 'evidence': 'GWAS, Animal Models', 'pmids': 950},
    {'gene': 'IRS1', 'gene_id': 3667, 'score': 0.79, 'evidence': 'Literature, Animal Models', 'pmids': 850},
    # ... hundreds more genes with lower scores
]

# Filtering strategy:
high_confidence = [g for g in t2dm_genes if g['score'] >= 0.7]
print(f"High-confidence T2DM genes (score ≥ 0.7): {len(high_confidence)}")
# Typical result: 50-100 genes for well-studied disease
