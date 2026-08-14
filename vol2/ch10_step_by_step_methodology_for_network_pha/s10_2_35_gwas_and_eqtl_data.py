# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.3 Step 3: Disease Target Collection > 3.5 GWAS and eQTL Data
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
Integrating GWAS + eQTL for disease gene prioritization
"""

# Step 1: Get GWAS SNPs for disease
gwas_snps = [
    {'snp': 'rs7903146', 'gene': 'TCF7L2', 'p_value': 1.2e-15, 'OR': 1.37},
    {'snp': 'rs10811661', 'gene': 'CDKN2A/B', 'p_value': 3.4e-12, 'OR': 1.20},
    # ... more SNPs
]

# Step 2: Check if SNPs are eQTLs (affect gene expression)
eqtl_data = [
    {'snp': 'rs7903146', 'affects_gene': 'TCF7L2', 'tissue': 'Pancreas', 'effect': 'Decreased expression'},
    # ... more eQTLs
]

# Step 3: Prioritize genes with BOTH GWAS AND eQTL evidence
prioritized = [
    {'gene': 'TCF7L2', 'evidence': ['GWAS (p=1.2e-15)', 'eQTL (pancreas)'], 'confidence': 'HIGH'}
]

# These genes have strong genetic + functional evidence for disease association
