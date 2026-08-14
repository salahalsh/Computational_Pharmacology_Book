# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.1 Step 1: Compound/Drug Selection > 1.2 ADME Property Screening
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def check_lipinski_rule_of_five(compound):
    """
    Lipinski's Rule of Five for oral drug-likeness
    
    Criteria (no more than one violation):
    - Molecular weight ≤ 500 Da
    - LogP (lipophilicity) ≤ 5
    - Hydrogen bond donors ≤ 5
    - Hydrogen bond acceptors ≤ 10
    
    Parameters:
    -----------
    compound : dict
        Dictionary with 'MW', 'LogP', 'HBD', 'HBA' keys
        
    Returns:
    --------
    bool : Passes Lipinski's Rule (≤1 violation)
    """
    violations = 0
    
    if compound['MW'] > 500:
        violations += 1
        print(f"⚠️ MW violation: {compound['MW']:.1f} Da (>500)")
    
    if compound['LogP'] > 5:
        violations += 1
        print(f"⚠️ LogP violation: {compound['LogP']:.2f} (>5)")
    
    if compound['HBD'] > 5:
        violations += 1
        print(f"⚠️ HBD violation: {compound['HBD']} (>5)")
    
    if compound['HBA'] > 10:
        violations += 1
        print(f"⚠️ HBA violation: {compound['HBA']} (>10)")
    
    if violations <= 1:
        print(f"✅ PASS: {violations} violation(s) - Drug-like")
        return True
    else:
        print(f"❌ FAIL: {violations} violations - Not drug-like")
        return False

# Example usage:
metformin = {
    'name': 'Metformin',
    'MW': 129.16,
    'LogP': -1.43,
    'HBD': 5,
    'HBA': 2
}

berberine = {
    'name': 'Berberine',
    'MW': 336.36,
    'LogP': 3.6,
    'HBD': 0,
    'HBA': 4
}

# Check drug-likeness
check_lipinski_rule_of_five(metformin)
# Output: ✅ PASS: 0 violation(s) - Drug-like

check_lipinski_rule_of_five(berberine)
# Output: ✅ PASS: 0 violation(s) - Drug-like
