# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.3 Step 16: Hypothesis Refinement > 16.1 Prediction Accuracy Assessment
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def evaluate_prediction_accuracy(initial_hypotheses, experimental_results):
    """
    Evaluate accuracy of initial network-based hypotheses
    
    Parameters:
    -----------
    initial_hypotheses : dict
        Initial predictions: {hypothesis_id: {'type': ..., 'predicted': ..., 'targets': [...]}}
    experimental_results : dict
        Validation results: {hypothesis_id: {'validated': True/False, 'evidence': ...}}
        
    Returns:
    --------
    pandas.DataFrame : Accuracy assessment
    """
    results = []
    
    for hyp_id in initial_hypotheses.keys():
        hyp = initial_hypotheses[hyp_id]
        exp = experimental_results.get(hyp_id, {'validated': None})
        
        results.append({
            'hypothesis_id': hyp_id,
            'type': hyp['type'],
            'predicted': hyp.get('predicted'),
            'validated': exp.get('validated'),
            'status': 'Confirmed' if exp.get('validated') == True 
                     else 'Rejected' if exp.get('validated') == False 
                     else 'Untested',
            'evidence': exp.get('evidence', 'Not available')
        })
    
    results_df = pd.DataFrame(results)
    
    # Calculate success rate
    tested = results_df[results_df['status'].isin(['Confirmed', 'Rejected'])]
    if len(tested) > 0:
        success_rate = (tested['status'] == 'Confirmed').sum() / len(tested)
    else:
        success_rate = 0
    
    print(f"✅ Hypothesis Validation Summary:")
    print(f"   - Total hypotheses: {len(results_df)}")
    print(f"   - Tested: {len(tested)}")
    print(f"   - Confirmed: {(results_df['status'] == 'Confirmed').sum()}")
    print(f"   - Rejected: {(results_df['status'] == 'Rejected').sum()}")
    print(f"   - Success rate: {success_rate:.1%}")
    
    return results_df

# Example:
# hypotheses = {
#     'H1': {'type': 'target', 'predicted': 'AMPK is primary target', 'targets': ['AMPK']},
#     'H2': {'type': 'pathway', 'predicted': 'Activates insulin signaling', 'targets': ['INSR', 'IRS1']},
#     'H3': {'type': 'mechanism', 'predicted': 'Inhibits mTOR via AMPK', 'targets': ['AMPK', 'mTOR']}
# }
# 
# validations = {
#     'H1': {'validated': True, 'evidence': 'CETSA ΔTm=+8°C, p<0.001'},
#     'H2': {'validated': True, 'evidence': 'Western blot: p-AKT↑ 2.5×, p=0.003'},
#     'H3': {'validated': True, 'evidence': 'p-mTOR↓ 0.4×, p=0.01'}
# }
# 
# accuracy_df = evaluate_prediction_accuracy(hypotheses, validations)
