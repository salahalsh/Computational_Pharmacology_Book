# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 1: Traditional Chinese Medicine Formula > Step 3: Target Prediction (10.2)
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def predict_tcm_targets(compounds_df):
    """
    Predict targets for all TCM compounds
    """
    # Simulate SwissTargetPrediction results
    # In practice, use actual API or web scraping
    
    target_predictions = {
        'Berberine': [
            {'Target': 'AKR1B1', 'Probability': 0.92, 'Known_Activity': 'Yes'},
            {'Target': 'ACHE', 'Probability': 0.88, 'Known_Activity': 'Yes'},
            {'Target': 'PRKAA1', 'Probability': 0.85, 'Known_Activity': 'Yes'},  # AMPK
            {'Target': 'PTPN1', 'Probability': 0.82, 'Known_Activity': 'Yes'},
            {'Target': 'DPP4', 'Probability': 0.79, 'Known_Activity': 'Yes'},
            {'Target': 'GCK', 'Probability': 0.75, 'Known_Activity': 'Yes'},
            {'Target': 'INSR', 'Probability': 0.73, 'Known_Activity': 'No'},
            {'Target': 'IRS1', 'Probability': 0.70, 'Known_Activity': 'No'},
        ],
        'Palmatine': [
            {'Target': 'ACHE', 'Probability': 0.90, 'Known_Activity': 'Yes'},
            {'Target': 'AKR1B1', 'Probability': 0.87, 'Known_Activity': 'Yes'},
            {'Target': 'PRKAA1', 'Probability': 0.75, 'Known_Activity': 'No'},
            {'Target': 'DPP4', 'Probability': 0.72, 'Known_Activity': 'No'},
        ],
        'Coptisine': [
            {'Target': 'ACHE', 'Probability': 0.89, 'Known_Activity': 'Yes'},
            {'Target': 'AKR1B1', 'Probability': 0.85, 'Known_Activity': 'Yes'},
            {'Target': 'PRKAA1', 'Probability': 0.78, 'Known_Activity': 'No'},
        ],
        'Epiberberine': [
            {'Target': 'ACHE', 'Probability': 0.86, 'Known_Activity': 'Yes'},
            {'Target': 'AKR1B1', 'Probability': 0.84, 'Known_Activity': 'Yes'},
            {'Target': 'PRKAA1', 'Probability': 0.76, 'Known_Activity': 'No'},
            {'Target': 'PTPN1', 'Probability': 0.74, 'Known_Activity': 'No'},
        ]
    }
    
    # Flatten to DataFrame
    all_predictions = []
    for compound, targets in target_predictions.items():
        for target_info in targets:
            all_predictions.append({
                'Compound': compound,
                'Target': target_info['Target'],
                'Probability': target_info['Probability'],
                'Known_Activity': target_info['Known_Activity']
            })
    
    predictions_df = pd.DataFrame(all_predictions)
    
    # Identify shared targets (synergy candidates)
    target_counts = predictions_df['Target'].value_counts()
    shared_targets = target_counts[target_counts >= 2].index.tolist()
    
    print("✅ Target Prediction Complete")
    print(f"   - Total compound-target pairs: {len(predictions_df)}")
    print(f"   - Unique targets: {predictions_df['Target'].nunique()}")
    print(f"   - Shared targets (≥2 compounds): {len(shared_targets)}")
    print(f"   - Shared targets: {', '.join(shared_targets)}")
    
    return predictions_df, shared_targets

predictions_df, shared_targets = predict_tcm_targets(compounds_df)
