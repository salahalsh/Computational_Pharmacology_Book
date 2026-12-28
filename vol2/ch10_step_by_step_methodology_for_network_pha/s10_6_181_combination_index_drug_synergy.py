# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.5 Step 18: Synergy and Multi-Target Effects > 18.1 Combination Index (Drug Synergy)
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def calculate_combination_index(drug_a_ic50, drug_b_ic50, 
                                 combo_dose_a, combo_dose_b, 
                                 combo_effect):
    """
    Calculate Combination Index using Chou-Talalay method
    
    CI < 1: Synergism
    CI = 1: Additive
    CI > 1: Antagonism
    
    Parameters:
    -----------
    drug_a_ic50 : float
        IC50 of drug A alone
    drug_b_ic50 : float
        IC50 of drug B alone
    combo_dose_a : float
        Dose of drug A in combination
    combo_dose_b : float
        Dose of drug B in combination
    combo_effect : float
        Effect level achieved (e.g., 0.5 for 50% inhibition)
        
    Returns:
    --------
    float : Combination Index
    """
    # CI = (D_A / D_A,eff) + (D_B / D_B,eff)
    # Where D_A,eff is the dose of A alone that produces the effect
    
    # For IC50 analysis (50% effect):
    ci = (combo_dose_a / drug_a_ic50) + (combo_dose_b / drug_b_ic50)
    
    if ci < 0.9:
        interpretation = 'Strong synergism'
    elif ci < 1.0:
        interpretation = 'Moderate synergism'
    elif ci < 1.1:
        interpretation = 'Additive'
    else:
        interpretation = 'Antagonism'
    
    print(f"✅ Combination Index Analysis:")
    print(f"   - CI = {ci:.3f}")
    print(f"   - Interpretation: {interpretation}")
    
    return ci, interpretation

def analyze_synergy_matrix(drugs, ic50_data, combo_data):
    """
    Analyze synergy across multiple drug combinations
    
    Parameters:
    -----------
    drugs : list
        List of drug names
    ic50_data : dict
        IC50 values: {drug_name: ic50}
    combo_data : dict
        Combination data: {(drug_a, drug_b): {'dose_a': X, 'dose_b': Y, 'effect': Z}}
        
    Returns:
    --------
    pandas.DataFrame : Synergy matrix
    """
    n_drugs = len(drugs)
    ci_matrix = np.zeros((n_drugs, n_drugs))
    
    for i, drug_a in enumerate(drugs):
        for j, drug_b in enumerate(drugs):
            if i == j:
                ci_matrix[i, j] = 1.0  # Self-combination
            elif (drug_a, drug_b) in combo_data:
                combo = combo_data[(drug_a, drug_b)]
                ci, _ = calculate_combination_index(
                    ic50_data[drug_a],
                    ic50_data[drug_b],
                    combo['dose_a'],
                    combo['dose_b'],
                    combo['effect']
                )
                ci_matrix[i, j] = ci
            elif (drug_b, drug_a) in combo_data:
                # Use reverse combination
                combo = combo_data[(drug_b, drug_a)]
                ci, _ = calculate_combination_index(
                    ic50_data[drug_b],
                    ic50_data[drug_a],
                    combo['dose_b'],
                    combo['dose_a'],
                    combo['effect']
                )
                ci_matrix[i, j] = ci
            else:
                ci_matrix[i, j] = np.nan
    
    # Create DataFrame
    ci_df = pd.DataFrame(ci_matrix, index=drugs, columns=drugs)
    
    # Plot heatmap
    fig, ax = plt.subplots(figsize=(8, 7))
    
    import seaborn as sns
    sns.heatmap(ci_df, annot=True, fmt='.2f', cmap='RdYlGn_r',
                center=1.0, vmin=0.5, vmax=1.5,
                cbar_kws={'label': 'Combination Index'},
                linewidths=0.5, linecolor='black',
                ax=ax)
    
    ax.set_title('Drug Synergy Matrix (Combination Index)', 
                 fontsize=14, fontweight='bold')
    ax.set_xlabel('Drug B', fontsize=12, fontweight='bold')
    ax.set_ylabel('Drug A', fontsize=12, fontweight='bold')
    
    # Add interpretation text
    ax.text(0.5, -0.15, 'CI < 1: Synergism | CI = 1: Additive | CI > 1: Antagonism',
            transform=ax.transAxes, ha='center', fontsize=10, style='italic')
    
    plt.tight_layout()
    plt.savefig('synergy_matrix.png', dpi=300, bbox_inches='tight')
    
    print(f"✅ Synergy Matrix Generated")
    
    return ci_df, fig

# Example:
# drugs = ['Metformin', 'Berberine', 'Curcumin']
# ic50_values = {'Metformin': 100, 'Berberine': 50, 'Curcumin': 75}
# 
# combinations = {
#     ('Metformin', 'Berberine'): {'dose_a': 40, 'dose_b': 20, 'effect': 0.5},
#     ('Metformin', 'Curcumin'): {'dose_a': 50, 'dose_b': 30, 'effect': 0.5},
#     ('Berberine', 'Curcumin'): {'dose_a': 25, 'dose_b': 35, 'effect': 0.5}
# }
# 
# ci_matrix, fig = analyze_synergy_matrix(drugs, ic50_values, combinations)
