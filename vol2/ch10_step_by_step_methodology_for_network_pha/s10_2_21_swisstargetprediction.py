# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.2 Step 2: Target Prediction > 2.1 SwissTargetPrediction
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
Example SwissTargetPrediction output (Metformin)
"""

predictions = [
    {'Target': 'AMP-activated protein kinase', 'UniProt': 'Q13131', 'Probability': 0.85, 'Class': 'Kinase'},
    {'Target': 'Mitochondrial complex I', 'UniProt': 'O75438', 'Probability': 0.72, 'Class': 'Oxidoreductase'},
    {'Target': 'Organic cation transporter 1', 'UniProt': 'O15245', 'Probability': 0.68, 'Class': 'Transporter'},
    {'Target': 'Glycogen phosphorylase', 'UniProt': 'P11216', 'Probability': 0.45, 'Class': 'Transferase'},
    # ... additional predictions with lower probability
]

# Filtering strategy:
confidence_threshold = 0.6  # Typical cutoff

high_confidence = [p for p in predictions if p['Probability'] >= confidence_threshold]
print(f"High-confidence targets (P≥{confidence_threshold}): {len(high_confidence)}")
# Output: 3 targets (AMPK, Complex I, OCT1)

# These become your candidate targets for network construction
