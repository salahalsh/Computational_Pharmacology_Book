# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.2 Step 2: Target Prediction > 2.2 SEA (Similarity Ensemble Approach)
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

sea_predictions = [
    {'Target': 'AMPK alpha-1', 'E-value': 3.2e-15, 'MaxTC': 0.45},
    {'Target': 'Adenylate kinase', 'E-value': 1.8e-8, 'MaxTC': 0.38},
    {'Target': 'Glucose-6-phosphatase', 'E-value': 4.5e-6, 'MaxTC': 0.32},
    # MaxTC = Maximum Tanimoto Coefficient (structural similarity)
]

# Filter by E-value:
significant = [p for p in sea_predictions if p['E-value'] < 1e-10]
print(f"Statistically significant targets: {len(significant)}")
