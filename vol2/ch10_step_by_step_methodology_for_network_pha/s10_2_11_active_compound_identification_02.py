# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.1 Step 1: Compound/Drug Selection > 1.1 Active Compound Identification
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
Example: Huang-Lian-Jie-Du Decoction (HLJDD)
A 4-herb TCM formula for inflammation and diabetes
"""

# Step 1: Identify constituent herbs
formula_composition = {
    'formula_name': 'Huang-Lian-Jie-Du Decoction (HLJDD)',
    'herbs': [
        {'herb': 'Coptis chinensis (Huang Lian)', 'ratio': 3},
        {'herb': 'Scutellaria baicalensis (Huang Qin)', 'ratio': 2},
        {'herb': 'Phellodendron amurense (Huang Bai)', 'ratio': 2},
        {'herb': 'Gardenia jasminoides (Zhi Zi)', 'ratio': 3}
    ]
}

# Step 2: Identify active compounds from each herb
active_compounds = {
    'Coptis chinensis': [
        {'name': 'Berberine', 'PubChem_CID': '2353', 'SMILES': 'COc1ccc2cc3[n+](cc2c1OC)CCc4cc5OCOc5cc4-3'},
        {'name': 'Coptisine', 'PubChem_CID': '72322', 'SMILES': 'COc1ccc2c(c1OC)Cc3cc4OCOc4cc3[n+]2C'},
        {'name': 'Palmatine', 'PubChem_CID': '19009', 'SMILES': 'COc1ccc2cc3[n+](cc2c1OC)CCc4cc(OC)c(OC)cc4-3'}
    ],
    'Scutellaria baicalensis': [
        {'name': 'Baicalein', 'PubChem_CID': '5281605', 'SMILES': 'C1=CC=C(C=C1)C2=CC(=O)C3=C(O2)C=C(C(=C3O)O)O'},
        {'name': 'Baicalin', 'PubChem_CID': '64982', 'SMILES': 'C1=CC=C(C=C1)C2=CC(=O)C3=C(C(=C(C=C3O2)O[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)C(=O)O)O)O)O)O)O'}
    ],
    # ... additional compounds for other herbs
}

# Step 3: Filter by drug-likeness (see next section)
# Step 4: Select top compounds for network analysis (typically 5-20 per formula)
