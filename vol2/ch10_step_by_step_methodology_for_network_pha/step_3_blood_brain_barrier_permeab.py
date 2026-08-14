# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 3: Multi-Target Drug Discovery for Alzheimer's Disease > Step 3: Blood-Brain Barrier Permeability
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def predict_bbb_penetration(compound_smiles):
    """
    Predict blood-brain barrier penetration
    """
    from rdkit import Chem
    from rdkit.Chem import Descriptors, Lipinski
    
    mol = Chem.MolFromSmiles(compound_smiles)
    
    # CNS drug-like properties (Lipinski + CNS rules)
    properties = {
        'MW': Descriptors.MolWt(mol),
        'LogP': Descriptors.MolLogP(mol),
        'HBD': Descriptors.NumHDonors(mol),
        'HBA': Descriptors.NumHAcceptors(mol),
        'TPSA': Descriptors.TPSA(mol),
        'Rotatable': Descriptors.NumRotatableBonds(mol),
        'Aromatic_Rings': Lipinski.NumAromaticRings(mol)
    }
    
    # BBB permeability rules
    # Wager et al., ACS Chem Neurosci 2010
    bbb_rules = {
        'MW': (properties['MW'] < 500, 'MW < 500'),
        'LogP': (1 < properties['LogP'] < 5, '1 < LogP < 5'),
        'HBD': (properties['HBD'] <= 3, 'HBD ≤ 3'),
        'HBA': (properties['HBA'] <= 8, 'HBA ≤ 8'),
        'TPSA': (properties['TPSA'] <= 90, 'TPSA ≤ 90 Ų'),
        'Rotatable': (properties['Rotatable'] <= 8, 'Rotatable bonds ≤ 8')
    }
    
    passes = sum(1 for v, _ in bbb_rules.values() if v)
    
    # BBB score (0-1)
    bbb_score = passes / len(bbb_rules)
    
    # Predict BBB class
    if bbb_score >= 0.83:  # 5/6 or 6/6
        bbb_class = 'High BBB penetration expected'
    elif bbb_score >= 0.67:  # 4/6
        bbb_class = 'Moderate BBB penetration'
    else:
        bbb_class = 'Poor BBB penetration'
    
    print("✅ BBB Penetration Prediction")
    print(f"\nCompound Properties:")
    for prop, value in properties.items():
        print(f"   - {prop}: {value:.2f}")
    
    print(f"\nBBB Rules Assessment:")
    for rule, (passed, description) in bbb_rules.items():
        status = '✓' if passed else '✗'
        print(f"   {status} {description}")
    
    print(f"\nBBB Score: {bbb_score:.2f} ({passes}/6 rules)")
    print(f"Prediction: {bbb_class}")
    
    # PAMPA-BBB assay recommendation
    print(f"\n📋 Validation: PAMPA-BBB assay")
    print(f"   Expected Pe: >4 × 10⁻⁶ cm/s (high penetration)")
    
    return properties, bbb_score, bbb_class

# Test lead compound
lead_smiles = 'COc1ccc(cc1OC)CCNc2ncnc3c2cc(cc3)Oc4ccccc4'
properties, bbb_score, bbb_class = predict_bbb_penetration(lead_smiles)
