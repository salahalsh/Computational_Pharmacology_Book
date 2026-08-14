# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.1 Step 14: Statistical Analysis of Network Results > 14.1 Network Topology Statistics
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import networkx as nx
from scipy import stats
from scipy.optimize import curve_fit

def analyze_degree_distribution(G):
    """
    Analyze network degree distribution and test for scale-free property
    
    Parameters:
    -----------
    G : networkx.Graph
        Network to analyze
        
    Returns:
    --------
    dict : Statistical results and fit parameters
    """
    # Calculate degree for all nodes
    degrees = [d for n, d in G.degree()]
    
    # Degree distribution
    degree_counts = pd.Series(degrees).value_counts().sort_index()
    
    # Test for scale-free (power-law) distribution
    # P(k) ~ k^(-γ)
    
    def power_law(k, gamma, c):
        return c * k ** (-gamma)
    
    # Fit power law (log-log space)
    k_values = degree_counts.index.values[1:]  # Exclude degree 0
    p_k = degree_counts.values[1:] / degree_counts.sum()
    
    # Log-log regression
    log_k = np.log10(k_values)
    log_p = np.log10(p_k)
    
    slope, intercept = np.polyfit(log_k, log_p, 1)
    gamma = -slope
    
    # Calculate R²
    log_p_pred = slope * log_k + intercept
    ss_res = np.sum((log_p - log_p_pred) ** 2)
    ss_tot = np.sum((log_p - log_p.mean()) ** 2)
    r_squared = 1 - (ss_res / ss_tot)
    
    # Kolmogorov-Smirnov test for power-law
    # Generate theoretical power-law distribution
    k_theory = np.arange(1, max(degrees) + 1)
    p_theory = power_law(k_theory, gamma, 10**intercept)
    p_theory = p_theory / p_theory.sum()
    
    # Empirical CDF
    empirical_cdf = np.cumsum(p_k) / np.sum(p_k)
    
    # Theoretical CDF (for observed k values)
    theoretical_cdf = []
    for k in k_values:
        theoretical_cdf.append(np.sum(p_theory[:k]))
    theoretical_cdf = np.array(theoretical_cdf)
    
    # KS statistic
    ks_stat = np.max(np.abs(empirical_cdf - theoretical_cdf))
    
    results = {
        'mean_degree': np.mean(degrees),
        'median_degree': np.median(degrees),
        'max_degree': max(degrees),
        'power_law_gamma': gamma,
        'power_law_R2': r_squared,
        'KS_statistic': ks_stat,
        'is_scale_free': r_squared > 0.8 and gamma > 1.5
    }
    
    print(f"✅ Degree Distribution Analysis:")
    print(f"   - Mean degree: {results['mean_degree']:.2f}")
    print(f"   - Power-law exponent (γ): {gamma:.2f}")
    print(f"   - R²: {r_squared:.3f}")
    print(f"   - Scale-free network: {'Yes' if results['is_scale_free'] else 'No'}")
    
    return results, degree_counts

def plot_degree_distribution(degree_counts, gamma, r_squared):
    """
    Plot degree distribution in log-log scale
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    
    # Linear scale
    ax1.bar(degree_counts.index, degree_counts.values, 
            color='#4472C4', edgecolor='black', linewidth=0.5)
    ax1.set_xlabel('Degree (k)', fontsize=12, fontweight='bold')
    ax1.set_ylabel('Frequency', fontsize=12, fontweight='bold')
    ax1.set_title('Degree Distribution (Linear Scale)', fontsize=13, fontweight='bold')
    ax1.grid(True, alpha=0.3)
    
    # Log-log scale
    k_values = degree_counts.index.values[1:]
    p_k = degree_counts.values[1:] / degree_counts.sum()
    
    ax2.loglog(k_values, p_k, 'o', color='#4472C4', 
               markersize=8, markerfacecolor='white', 
               markeredgewidth=2, label='Observed')
    
    # Fit line
    log_k = np.log10(k_values)
    log_p = np.log10(p_k)
    slope, intercept = np.polyfit(log_k, log_p, 1)
    
    k_fit = np.logspace(np.log10(k_values.min()), np.log10(k_values.max()), 50)
    p_fit = 10**(slope * np.log10(k_fit) + intercept)
    
    ax2.plot(k_fit, p_fit, '-', color='#C00000', linewidth=2,
             label=f'Power-law fit\nγ={gamma:.2f}, R²={r_squared:.3f}')
    
    ax2.set_xlabel('Degree (k)', fontsize=12, fontweight='bold')
    ax2.set_ylabel('P(k)', fontsize=12, fontweight='bold')
    ax2.set_title('Degree Distribution (Log-Log Scale)', fontsize=13, fontweight='bold')
    ax2.legend(loc='best')
    ax2.grid(True, alpha=0.3, which='both')
    
    for ax in [ax1, ax2]:
        ax.spines['right'].set_visible(False)
        ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig('degree_distribution_analysis.png', dpi=300, bbox_inches='tight')
    
    return fig

# Example usage:
# G = nx.read_graphml('integrated_network.graphml')
# results, degree_counts = analyze_degree_distribution(G)
# fig = plot_degree_distribution(degree_counts, results['power_law_gamma'], results['power_law_R2'])
