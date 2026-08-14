# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.1 Step 1: Compound/Drug Selection > 1.3 Database Mining
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
PubChem Search Example
URL: https://pubchem.ncbi.nlm.nih.gov/
"""

# Search strategies:
search_methods = {
    'By Name': 'Type "Metformin" in search box',
    'By SMILES': 'Paste SMILES string: CN(C)C(=N)NC(=N)N',
    'By InChI': 'Paste InChI or InChIKey',
    'By CAS': 'Chemical Abstract Service number: 657-24-9',
    'By Structure': 'Draw structure using editor'
}

# What to extract from PubChem record:
extract_from_pubchem = {
    'Identifiers': ['PubChem CID', 'SMILES', 'InChI', 'InChIKey', 'Molecular Formula'],
    'Structures': ['2D structure', '3D conformer (SDF file)'],
    'Physical Properties': ['Molecular Weight', 'XLogP', 'TPSA', 'Complexity'],
    'Pharmacology': ['Drug and Medication Information', 'Mechanism of Action'],
    'Literature': ['Associated PubMed articles', 'Patents'],
    'Bioactivity': ['BioAssay results', 'Target annotations']
}

# Download options:
downloads = {
    'SDF file': 'For 3D structure (docking input)',
    'CSV/TSV': 'For batch properties',
    'JSON': 'For programmatic access'
}
