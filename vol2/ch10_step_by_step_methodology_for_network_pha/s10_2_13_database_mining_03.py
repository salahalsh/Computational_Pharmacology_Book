# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.1 Step 1: Compound/Drug Selection > 1.3 Database Mining
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
ChEMBL for Bioactivity Data
URL: https://www.ebi.ac.uk/chembl/
"""

# What ChEMBL provides:
chembl_features = {
    'Bioactivity Data': 'IC50, Ki, EC50 from published assays',
    'Target Information': 'Protein targets with activity measurements',
    'Drug Discovery': 'SAR (structure-activity relationship) data',
    'Downloadable': 'Entire database freely available'
}

# Search ChEMBL:
search_example = {
    'Query': 'Metformin',
    'ChEMBL ID': 'CHEMBL1431',
    'Activities': '~500 bioactivity measurements',
    'Targets': '~50 protein targets tested',
    'Assay Types': 'Binding (Ki), Functional (IC50, EC50), ADMET'
}

# Useful for:
use_cases = [
    'Validating predicted targets (is there experimental evidence?)',
    'Finding known activities to compare predictions',
    'Identifying off-target effects',
    'Building training sets for ML models'
]
