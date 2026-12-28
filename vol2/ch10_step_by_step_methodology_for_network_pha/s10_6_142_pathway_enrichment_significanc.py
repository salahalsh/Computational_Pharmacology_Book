# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.1 Step 14: Statistical Analysis of Network Results > 14.2 Pathway Enrichment Significance
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

def correct_multiple_testing(p_values, method='fdr_bh', alpha=0.05):
    """
    Apply multiple testing correction to p-values
    
    Parameters:
    -----------
    p_values : array or dict
        P-values to correct
    method : str
        Correction method:
        - 'bonferroni': Bonferroni correction (most conservative)
        - 'fdr_bh': Benjamini-Hochberg FDR (recommended)
        - 'fdr_by': Benjamini-Yekutieli FDR (for dependent tests)
    alpha : float
        Significance threshold
        
    Returns:
    --------
    dict : Corrected p-values and significance
    """
    from statsmodels.stats.multitest import multipletests
    
    # Convert dict to array if needed
    if isinstance(p_values, dict):
        pathway_names = list(p_values.keys())
        p_array = np.array(list(p_values.values()))
    else:
        pathway_names = None
        p_array = np.array(p_values)
    
    # Apply correction
    reject, p_corrected, _, _ = multipletests(p_array, alpha=alpha, method=method)
    
    # Prepare results
    if pathway_names:
        results = pd.DataFrame({
            'pathway': pathway_names,
            'p_value': p_array,
            'p_adjusted': p_corrected,
            'significant': reject
        })
        results = results.sort_values('p_adjusted')
    else:
        results = pd.DataFrame({
            'p_value': p_array,
            'p_adjusted': p_corrected,
            'significant': reject
        })
    
    n_significant_raw = (p_array < alpha).sum()
    n_significant_corrected = reject.sum()
    
    print(f"✅ Multiple Testing Correction ({method.upper()}):")
    print(f"   - Total tests: {len(p_array)}")
    print(f"   - Significant (raw p<{alpha}): {n_significant_raw}")
    print(f"   - Significant (adjusted p<{alpha}): {n_significant_corrected}")
    print(f"   - Correction factor: {n_significant_raw/max(n_significant_corrected, 1):.2f}×")
    
    return results

# Example:
# pathway_pvalues = {
#     'Insulin signaling': 1.2e-10,
#     'AMPK signaling': 3.4e-8,
#     'PI3K-Akt pathway': 5.6e-7,
#     'mTOR pathway': 2.3e-5,
#     'Glucose metabolism': 8.9e-4
# }
# corrected = correct_multiple_testing(pathway_pvalues, method='fdr_bh')
