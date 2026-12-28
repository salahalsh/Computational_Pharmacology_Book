# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.2 Step 15: Integration of Computational and Experimental Data > 15.1 Correlation Analysis
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from scipy import stats

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def correlate_computational_experimental(comp_data, exp_data, method='spearman'):
    """
    Correlate computational predictions with experimental results
    
    Parameters:
    -----------
    comp_data : dict or pandas.Series
        Computational predictions (e.g., docking scores, centrality)
    exp_data : dict or pandas.Series
        Experimental measurements (e.g., IC50, fold-change)
    method : str
        Correlation method: 'pearson', 'spearman', 'kendall'
        
    Returns:
    --------
    dict : Correlation statistics
    """
    # Convert to DataFrame for alignment
    if isinstance(comp_data, dict):
        comp_data = pd.Series(comp_data)
    if isinstance(exp_data, dict):
        exp_data = pd.Series(exp_data)
    
    # Align data (only shared targets/genes)
    df = pd.DataFrame({
        'computational': comp_data,
        'experimental': exp_data
    }).dropna()
    
    if len(df) < 3:
        print("❌ Error: Insufficient overlapping data points")
        return None
    
    # Calculate correlation
    if method == 'pearson':
        corr, p_value = stats.pearsonr(df['computational'], df['experimental'])
    elif method == 'spearman':
        corr, p_value = stats.spearmanr(df['computational'], df['experimental'])
    elif method == 'kendall':
        corr, p_value = stats.kendalltau(df['computational'], df['experimental'])
    
    # Classification of correlation strength
    if abs(corr) > 0.7:
        strength = 'Strong'
    elif abs(corr) > 0.4:
        strength = 'Moderate'
    elif abs(corr) > 0.2:
        strength = 'Weak'
    else:
        strength = 'Very weak'
    
    results = {
        'n_samples': len(df),
        'correlation': corr,
        'p_value': p_value,
        'strength': strength,
        'method': method,
        'data': df
    }
    
    print(f"✅ Computational-Experimental Correlation ({method.capitalize()}):")
    print(f"   - N overlapping targets: {len(df)}")
    print(f"   - Correlation coefficient: {corr:.3f}")
    print(f"   - P-value: {p_value:.2e}")
    print(f"   - Strength: {strength}")
    
    return results

def plot_correlation(results, xlabel='Computational Score', ylabel='Experimental Value'):
    """
    Create correlation plot
    """
    df = results['data']
    corr = results['correlation']
    p_value = results['p_value']
    method = results['method']
    
    fig, ax = plt.subplots(figsize=(8, 8))
    
    # Scatter plot
    ax.scatter(df['computational'], df['experimental'], 
               s=100, color='#4472C4', alpha=0.6,
               edgecolors='black', linewidth=1)
    
    # Add regression line
    z = np.polyfit(df['computational'], df['experimental'], 1)
    p = np.poly1d(z)
    x_line = np.linspace(df['computational'].min(), df['computational'].max(), 100)
    ax.plot(x_line, p(x_line), '--', color='#C00000', linewidth=2,
            label=f'Linear fit')
    
    # Annotations
    ax.text(0.05, 0.95, 
            f'{method.capitalize()} ρ = {corr:.3f}\np = {p_value:.2e}\nn = {len(df)}',
            transform=ax.transAxes, fontsize=11,
            verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    ax.set_xlabel(xlabel, fontsize=12, fontweight='bold')
    ax.set_ylabel(ylabel, fontsize=12, fontweight='bold')
    ax.set_title('Computational vs Experimental Correlation', 
                 fontsize=14, fontweight='bold')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig('computational_experimental_correlation.png', dpi=300, bbox_inches='tight')
    
    return fig

# Example:
# comp_predictions = {'AMPK': -8.5, 'INSR': -7.2, 'IRS1': -6.8, 'PI3K': -7.9, 'AKT1': -7.5}
# exp_measurements = {'AMPK': 2.5, 'INSR': 1.8, 'IRS1': 1.4, 'PI3K': 2.2, 'AKT1': 2.0}
# 
# results = correlate_computational_experimental(comp_predictions, exp_measurements, method='spearman')
# fig = plot_correlation(results, 'Docking Score (kcal/mol)', 'Western Blot Fold-Change')
