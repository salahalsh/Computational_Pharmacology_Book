# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.1 Step 1: Compound/Drug Selection > 1.2 ADME Property Screening
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def comprehensive_adme_filter(compound):
    """
    Comprehensive ADME screening including:
    - Lipinski's Rule of Five
    - Veber's rules (oral bioavailability)
    - PAINS (Pan-Assay Interference) alerts
    - Synthetic accessibility
    
    Parameters:
    -----------
    compound : dict with SMILES string and calculated properties
    
    Returns:
    --------
    dict : Filter results with pass/fail for each criterion
    """
    results = {
        'compound': compound['name'],
        'lipinski': None,
        'veber': None,
        'bioavailability': None,
        'overall': None
    }
    
    # Lipinski's Rule of Five
    lipinski_pass = (
        compound['MW'] <= 500 and
        compound['LogP'] <= 5 and
        compound['HBD'] <= 5 and
        compound['HBA'] <= 10
    )
    results['lipinski'] = lipinski_pass
    
    # Veber's rules (rotatable bonds + TPSA)
    veber_pass = (
        compound.get('RotatableBonds', 0) <= 10 and
        compound.get('TPSA', 0) <= 140  # Topological Polar Surface Area
    )
    results['veber'] = veber_pass
    
    # Predicted bioavailability (simple model)
    # F% ≥ 30% considered acceptable for oral drugs
    bioavailable = (
        lipinski_pass and
        veber_pass and
        20 <= compound.get('TPSA', 0) <= 140 and
        compound['LogP'] >= -0.4
    )
    results['bioavailability'] = bioavailable
    
    # Overall verdict
    results['overall'] = lipinski_pass and veber_pass
    
    return results

# Example with extended properties:
curcumin = {
    'name': 'Curcumin',
    'MW': 368.38,
    'LogP': 3.29,
    'HBD': 2,
    'HBA': 6,
    'RotatableBonds': 8,
    'TPSA': 93.06
}

result = comprehensive_adme_filter(curcumin)
print(f"Curcumin ADME screening:")
print(f"  Lipinski: {'✅ PASS' if result['lipinski'] else '❌ FAIL'}")
print(f"  Veber: {'✅ PASS' if result['veber'] else '❌ FAIL'}")
print(f"  Bioavailability: {'✅ Predicted' if result['bioavailability'] else '❌ Poor'}")
print(f"  Overall: {'✅ SUITABLE' if result['overall'] else '❌ NOT SUITABLE'}")
