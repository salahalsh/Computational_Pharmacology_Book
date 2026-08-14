# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.2 Step 2: Target Prediction > 2.5 Reverse Docking
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

reverse_docking_results = [
    {'protein': 'AMPK (PDB: 4CFE)', 'docking_score': -10.2, 'predicted_affinity': 'Strong'},
    {'protein': 'HK2 (PDB: 2NZT)', 'docking_score': -8.7, 'predicted_affinity': 'Moderate'},
    {'protein': 'Complex I (PDB: 5LDW)', 'docking_score': -9.5, 'predicted_affinity': 'Good'},
    {'protein': 'Random protein X', 'docking_score': -6.2, 'predicted_affinity': 'Weak'},
]

# Filter significant predictions:
threshold = -8.0  # kcal/mol
significant_targets = [r for r in reverse_docking_results if r['docking_score'] < threshold]

print(f"Significant reverse docking predictions: {len(significant_targets)}")
# These targets validated by structure-based method
