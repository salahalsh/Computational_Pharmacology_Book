# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.5 Experimental Validation > 10.5.1 Step 11: In Vitro Validation > 11.3 Pathway Validation
# Source file: chapter_10_section_5_experimental_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

def analyze_western_blot(data_file):
    """
    Analyze Western blot densitometry data
    
    Parameters:
    -----------
    data_file : str
        CSV with columns: Protein, Treatment, Replicate, Signal, Loading_Control
        
    Returns:
    --------
    pandas.DataFrame : Statistical analysis results
    """
    # Load data
    df = pd.read_csv(data_file)
    
    # Normalize to loading control
    df['Normalized'] = df['Signal'] / df['Loading_Control']
    
    # Calculate fold-change vs control
    results = []
    
    for protein in df['Protein'].unique():
        protein_data = df[df['Protein'] == protein]
        
        control = protein_data[protein_data['Treatment'] == 'Control']['Normalized']
        
        for treatment in protein_data['Treatment'].unique():
            if treatment == 'Control':
                continue
            
            treated = protein_data[protein_data['Treatment'] == treatment]['Normalized']
            
            # Calculate fold-change
            fold_change = treated.mean() / control.mean()
            
            # Statistical test (t-test)
            t_stat, p_value = stats.ttest_ind(treated, control)
            
            # Significance
            if p_value < 0.001:
                sig = '***'
            elif p_value < 0.01:
                sig = '**'
            elif p_value < 0.05:
                sig = '*'
            else:
                sig = 'ns'
            
            results.append({
                'Protein': protein,
                'Treatment': treatment,
                'Fold_Change': fold_change,
                'Control_Mean': control.mean(),
                'Control_SEM': control.sem(),
                'Treated_Mean': treated.mean(),
                'Treated_SEM': treated.sem(),
                'p_value': p_value,
                'Significance': sig
            })
    
    results_df = pd.DataFrame(results)
    
    return results_df

def plot_western_blot_results(results_df, title='Western Blot Analysis'):
    """
    Create bar plot of Western blot results
    """
    fig, ax = plt.subplots(figsize=(10, 6))
    
    proteins = results_df['Protein'].unique()
    x = np.arange(len(proteins))
    width = 0.35
    
    # Assuming comparing one treatment vs control
    fold_changes = []
    sems = []
    significances = []
    
    for protein in proteins:
        row = results_df[results_df['Protein'] == protein].iloc[0]
        fold_changes.append(row['Fold_Change'])
        # Calculate SEM for fold change
        sem = row['Fold_Change'] * np.sqrt(
            (row['Treated_SEM']/row['Treated_Mean'])**2 + 
            (row['Control_SEM']/row['Control_Mean'])**2
        )
        sems.append(sem)
        significances.append(row['Significance'])
    
    # Plot bars
    bars = ax.bar(x, fold_changes, width, yerr=sems, capsize=5,
                   color='#4472C4', edgecolor='black', linewidth=1)
    
    # Add significance stars
    for i, (bar, sig) in enumerate(zip(bars, significances)):
        if sig != 'ns':
            height = bar.get_height() + sems[i]
            ax.text(bar.get_x() + bar.get_width()/2., height + 0.1,
                   sig, ha='center', va='bottom', fontsize=14, fontweight='bold')
    
    # Reference line at 1.0 (no change)
    ax.axhline(1.0, color='red', linestyle='--', linewidth=1, alpha=0.5)
    
    # Formatting
    ax.set_ylabel('Fold Change vs Control', fontsize=12, fontweight='bold')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(proteins, rotation=45, ha='right')
    ax.grid(axis='y', alpha=0.3)
    
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig('western_blot_analysis.png', dpi=300, bbox_inches='tight')
    
    print("✅ Western Blot Analysis:")
    for _, row in results_df.iterrows():
        print(f"   {row['Protein']}: {row['Fold_Change']:.2f}× ({row['Significance']})")
    
    return fig

# Example usage:
# results = analyze_western_blot('western_blot_data.csv')
# fig = plot_western_blot_results(results, 'Metformin Effects on Insulin Signaling')
