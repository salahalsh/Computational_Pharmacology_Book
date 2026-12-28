# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 1: Traditional Chinese Medicine Formula > Step 2: Compound Collection and Preparation (10.2)
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem
import requests

def get_tcm_compounds():
    """
    Retrieve major alkaloids from Coptis chinensis
    """
    # Major compounds with PubChem CIDs
    compounds = {
        'Berberine': {
            'CID': 2353,
            'SMILES': 'COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2',
            'Content': 'Major (5-8%)'
        },
        'Palmatine': {
            'CID': 19009,
            'SMILES': 'COC1=C(C2=C[N+]3=C(C=C2C=C1)C4=CC(=C(C=C4CC3)OC)OC)OC',
            'Content': 'Major (2-4%)'
        },
        'Coptisine': {
            'CID': 72322,
            'SMILES': 'C1C[N+]2=C(C=C3C=CC4=C(C3=C2)OCO4)C5=CC6=C(C=C51)OCO6',
            'Content': 'Moderate (1-2%)'
        },
        'Epiberberine': {
            'CID': 160876,
            'SMILES': 'COC1=C(C=C2C(=C1)CC[N+]3=C2C=C4C=CC5=C(C4=C3)OCO5)OC',
            'Content': 'Minor (0.5-1%)'
        }
    }
    
    # Calculate properties
    compound_data = []
    for name, info in compounds.items():
        mol = Chem.MolFromSmiles(info['SMILES'])
        
        compound_data.append({
            'Compound': name,
            'PubChem_CID': info['CID'],
            'SMILES': info['SMILES'],
            'Content': info['Content'],
            'MW': Descriptors.MolWt(mol),
            'LogP': Descriptors.MolLogP(mol),
            'HBD': Descriptors.NumHDonors(mol),
            'HBA': Descriptors.NumHAcceptors(mol),
            'TPSA': Descriptors.TPSA(mol),
            'Rotatable_Bonds': Descriptors.NumRotatableBonds(mol)
        })
    
    df = pd.DataFrame(compound_data)
    
    # Check Lipinski's Rule of Five
    df['Lipinski_Violations'] = (
        (df['MW'] > 500).astype(int) +
        (df['LogP'] > 5).astype(int) +
        (df['HBD'] > 5).astype(int) +
        (df['HBA'] > 10).astype(int)
    )
    
    print("✅ Coptis chinensis Compounds Retrieved")
    print(f"   - Total compounds: {len(df)}")
    print(f"   - Drug-like (≤1 violation): {(df['Lipinski_Violations'] <= 1).sum()}")
    
    return df

# Execute
compounds_df = get_tcm_compounds()
print("\n" + compounds_df.to_string(index=False))
