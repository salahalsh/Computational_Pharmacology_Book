# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.3 Interventional Data Integration > 8.3.5 Integration with Network Inference > Methods for Integration
# Source file: section_8_3_interventional_data_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def refine_network_with_perturbations(predicted_edges, perturbation_results, 
                                     fdr_threshold=0.05):
    """
    Refine predicted network using perturbation validation.
    
    Parameters
    ----------
    predicted_edges : DataFrame
        Predicted edges with columns: Source, Target, Score
    perturbation_results : DataFrame
        Results with columns: Perturbation, Gene, Log2FC, FDR
    fdr_threshold : float
        FDR threshold for validation
    
    Returns
    -------
    validated_edges : DataFrame
        Edges supported by perturbation data
    """
    validated = []
    
    for _, edge in predicted_edges.iterrows():
        source = edge['Source']
        target = edge['Target']
        
        # Check if source was perturbed
        pert_data = perturbation_results[
            (perturbation_results['Perturbation'] == source) &
            (perturbation_results['Gene'] == target)
        ]
        
        if len(pert_data) > 0:
            # Check if target changed significantly
            if (pert_data['FDR'].values[0] < fdr_threshold) and (abs(pert_data['Log2FC'].values[0]) > 0.5):
                validated.append({
                    'Source': source,
                    'Target': target,
                    'Predicted_Score': edge['Score'],
                    'Observed_Log2FC': pert_data['Log2FC'].values[0],
                    'FDR': pert_data['FDR'].values[0],
                    'Validated': True
                })
            else:
                validated.append({
                    'Source': source,
                    'Target': target,
                    'Predicted_Score': edge['Score'],
                    'Observed_Log2FC': pert_data['Log2FC'].values[0] if len(pert_data) > 0 else 0,
                    'FDR': pert_data['FDR'].values[0] if len(pert_data) > 0 else 1,
                    'Validated': False
                })
    
    return pd.DataFrame(validated)
