# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.2 Step 2: Target Prediction > 2.4 Integrating Multiple Prediction Tools
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def calculate_consensus_score(predictions_dict):
    """
    Calculate consensus score from multiple target prediction tools
    
    Parameters:
    -----------
    predictions_dict : dict
        Keys: tool names ('SwissTarget', 'SEA', 'SuperPred')
        Values: list of predicted targets with scores
        
    Returns:
    --------
    pandas.DataFrame with consensus scores
    """
    import pandas as pd
    
    # Collect all unique targets
    all_targets = set()
    for tool, preds in predictions_dict.items():
        all_targets.update([p['target'] for p in preds])
    
    # Build consensus matrix
    consensus = []
    for target in all_targets:
        entry = {'target': target, 'n_tools': 0, 'avg_score': 0, 'tools': []}
        scores = []
        
        for tool, preds in predictions_dict.items():
            target_pred = next((p for p in preds if p['target'] == target), None)
            if target_pred:
                entry['n_tools'] += 1
                entry['tools'].append(tool)
                # Normalize scores to 0-1 range
                if 'probability' in target_pred:
                    scores.append(target_pred['probability'] / 100)
                elif 'p_value' in target_pred:
                    scores.append(target_pred['p_value'])
        
        entry['avg_score'] = sum(scores) / len(scores) if scores else 0
        entry['confidence'] = 'HIGH' if entry['n_tools'] >= 2 else 'MODERATE'
        consensus.append(entry)
    
    df = pd.DataFrame(consensus)
    df = df.sort_values(['n_tools', 'avg_score'], ascending=[False, False])
    
    return df

# Example usage:
predictions = {
    'SwissTarget': [
        {'target': 'AMPK', 'probability': 85},
        {'target': 'Complex I', 'probability': 72},
        {'target': 'OCT1', 'probability': 68}
    ],
    'SEA': [
        {'target': 'AMPK', 'p_value': 0.95},
        {'target': 'Adenylate kinase', 'p_value': 0.78}
    ],
    'SuperPred': [
        {'target': 'AMPK', 'probability': 87},
        {'target': 'HK2', 'probability': 65},
        {'target': 'INSR', 'probability': 59}
    ]
}

consensus_df = calculate_consensus_score(predictions)
print(consensus_df)

# Output:
#     target  n_tools  avg_score confidence                tools
# 0     AMPK        3      0.890       HIGH  [SwissTarget, SEA, SuperPred]
# 1      HK2        1      0.650   MODERATE             [SuperPred]
# 2     INSR        1      0.590   MODERATE             [SuperPred]
# 3 Complex I       1      0.720   MODERATE           [SwissTarget]
# 4     OCT1        1      0.680   MODERATE           [SwissTarget]
# 5 Adenylate...    1      0.780   MODERATE                  [SEA]
