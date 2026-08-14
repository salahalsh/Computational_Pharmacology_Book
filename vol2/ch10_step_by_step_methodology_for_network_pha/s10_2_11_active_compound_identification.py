# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.1 Step 1: Compound/Drug Selection > 1.1 Active Compound Identification
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
Example: Metformin (diabetes drug being repurposed for cancer)
"""

# Database sources (in priority order):
sources = {
    'DrugBank': 'https://go.drugbank.com/',
    'PubChem': 'https://pubchem.ncbi.nlm.nih.gov/',
    'ChEMBL': 'https://www.ebi.ac.uk/chembl/',
    'ZINC': 'https://zinc.docking.org/'
}

# Information to collect:
compound_info = {
    'name': 'Metformin',
    'synonyms': ['1,1-Dimethylbiguanide', 'Glucophage'],
    'structure': {
        'SMILES': 'CN(C)C(=N)NC(=N)N',
        'InChI': 'InChI=1S/C4H11N5/c1-9(2)4(7)8-3(5)6/h1-2H3,(H5,5,6,7,8)',
        'InChIKey': 'XZWYZXLIPXDOLR-UHFFFAOYSA-N',
        'Molecular Formula': 'C4H11N5',
        'Molecular Weight': '129.16 g/mol'
    },
    'database_ids': {
        'DrugBank': 'DB00331',
        'PubChem CID': '4091',
        'ChEMBL': 'CHEMBL1431',
        'CAS': '657-24-9'
    },
    'approval_status': 'FDA-approved',
    'indication': 'Type 2 diabetes mellitus',
    'mechanism': 'AMPK activator, complex I inhibitor'
}
