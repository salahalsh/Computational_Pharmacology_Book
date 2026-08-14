# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.2 Over-Interpretation of Correlations > Problem: Correlation ≠ Causation
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def assess_evidence_strength(claim, evidence_dict):
    """
    Evaluate strength of evidence for a biological claim
    
    Evidence levels:
    1. Computational prediction only
    2. Literature support
    3. In vitro validation
    4. In vivo validation
    5. Clinical validation
    """
    evidence_score = {
        'computational': 1,
        'literature': 2,
        'in_vitro': 3,
        'in_vivo': 4,
        'clinical': 5
    }
    
    total_score = sum(evidence_score.get(k, 0) for k, v in evidence_dict.items() if v)
    max_score = sum(evidence_score.values())
    
    # Assess claim strength
    if total_score >= 12:  # In vivo + clinical
        strength = "STRONG - Causality established"
    elif total_score >= 6:  # In vitro validated
        strength = "MODERATE - Mechanism supported"
    elif total_score >= 3:  # Literature only
        strength = "WEAK - Hypothesis, needs validation"
    else:
        strength = "SPECULATIVE - Computational prediction only"
    
    print(f"CLAIM: {claim}")
    print(f"Evidence Strength: {strength}")
    print(f"Score: {total_score}/{max_score}")
    print("\nEvidence breakdown:")
    for etype, present in evidence_dict.items():
        status = "✓" if present else "✗"
        print(f"  {status} {etype.capitalize()}: {evidence_score.get(etype, 0)} points")
    
    # Recommendation
    if total_score < 6:
        print("\n⚠️  WARNING: Claim requires experimental validation")
        print("   Recommended: Perform in vitro/in vivo experiments")
    
    return strength, total_score

# Example 1: Over-claimed
claim1 = "Berberine directly activates AMPK to inhibit ACC1"
evidence1 = {
    'computational': True,  # Network prediction
    'literature': True,     # Papers on berberine-AMPK
    'in_vitro': False,      # No direct binding assay
    'in_vivo': False,
    'clinical': False
}
assess_evidence_strength(claim1, evidence1)

# Example 2: Well-supported
claim2 = "Berberine activates AMPK pathway"
evidence2 = {
    'computational': True,
    'literature': True,
    'in_vitro': True,   # AMPK phosphorylation shown
    'in_vivo': True,    # p-AMPK increased in mice
    'clinical': True    # Clinical trials show effects
}
assess_evidence_strength(claim2, evidence2)
