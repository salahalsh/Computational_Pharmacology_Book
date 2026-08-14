# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.2 Step 2: Target Prediction > 2.3 SuperPred
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

superpred_results = {
    'targets': [
        {'name': 'PRKAA1 (AMPK alpha-1)', 'probability': 87.3, 'ChEMBL': 'CHEMBL3972'},
        {'name': 'HK2 (Hexokinase-2)', 'probability': 65.2, 'ChEMBL': 'CHEMBL3868'},
        {'name': 'INSR (Insulin receptor)', 'probability': 58.9, 'ChEMBL': 'CHEMBL1824'}
    ],
    'indications': [
        {'name': 'Type 2 diabetes mellitus', 'probability': 92.1},
        {'name': 'Metabolic syndrome', 'probability': 74.3},
        {'name': 'Obesity', 'probability': 68.7}
    ],
    'applicability': 'High (compound similar to training set)'
}
