# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.1 Topological Analysis > 6.1.1 Degree Distribution and Scale-Free Properties > Complete Python Implementation
# Source file: section_6_1_topological_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
import numpy as np
import matplotlib.pyplot as plt
import powerlaw  # Alstott et al. 2014 (PLoS ONE 9:e85777) - MLE power-law fitting for heavy-tailed data
from collections import Counter

def analyze_degree_distribution(G, network_name="Network"):
    """
    Comprehensive degree distribution analysis for biological networks.
    
    Args:
        G: NetworkX graph
        network_name: Name for plotting
    
    Returns:
        dict with degree statistics and power-law fit parameters
    """
    # Compute degrees
    degrees = [G.degree(n) for n in G.nodes()]
    
    # Basic statistics
    stats = {
        'mean_degree': np.mean(degrees),
        'median_degree': np.median(degrees),
        'max_degree': np.max(degrees),
        'std_degree': np.std(degrees),
        'num_hubs': sum(1 for d in degrees if d > np.mean(degrees) + 2 * np.std(degrees))  # hubs: degree > mean + 2σ (matches hub_threshold below)
    }
    
    # Fit power-law distribution by maximum likelihood
    # P(k) ~ k^(-gamma) for k >= x_min; the `powerlaw` package (Alstott 2014) estimates
    # both the exponent alpha (= gamma) and the lower cutoff x_min above which the tail holds.
    non_zero_degrees = [d for d in degrees if d > 0]
    
    fit = powerlaw.Fit(non_zero_degrees, discrete=True)  # discrete=True: integer degrees
    gamma = fit.power_law.alpha  # genuine power-law exponent (heavy tail)
    xmin = fit.power_law.xmin    # degree above which the power-law tail is fitted
    stats['power_law_gamma'] = gamma
    stats['power_law_xmin'] = xmin
    
    # Assess scale-free evidence with the Clauset-Shalizi-Newman likelihood-ratio test
    # (Clauset et al. 2009, SIAM Rev 51:661). A high R^2 on a log-log degree histogram is
    # NOT evidence for scale-free: log-binned frequencies violate OLS assumptions and a
    # power law cannot be distinguished from a log-normal that way. Scale-free structure
    # must be TESTED, not assumed - genuinely scale-free networks are in fact rare in
    # empirical data (Broido & Clauset 2019, Nat Commun 10:1017).
    #
    # Compare power-law vs. log-normal: R = loglikelihood ratio, p = significance of the sign.
    # R > 0 favors power law; R < 0 favors log-normal. Only trust the sign when p < 0.05.
    R, p = fit.distribution_compare('power_law', 'lognormal')
    stats['loglik_ratio_pl_vs_lognormal'] = R
    stats['loglik_ratio_p'] = p
    # Support scale-free only when the power law is favored AND the comparison is significant.
    stats['is_scale_free'] = bool(R > 0 and p < 0.05)
    
    # Identify hub proteins (degree > mean + 2*std)
    hub_threshold = stats['mean_degree'] + 2 * stats['std_degree']
    hubs = [n for n in G.nodes() if G.degree(n) > hub_threshold]
    stats['hub_nodes'] = hubs
    stats['hub_threshold'] = hub_threshold
    
    return stats

def plot_degree_distribution(G, network_name="Network", save_path=None):
    """
    Create publication-quality degree distribution plots.
    """
    degrees = [G.degree(n) for n in G.nodes()]
    degree_counts = Counter(degrees)
    
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    
    # Linear scale histogram
    ax1 = axes[0]
    ax1.hist(degrees, bins=50, color='steelblue', alpha=0.7, edgecolor='black')
    ax1.axvline(np.mean(degrees), color='red', linestyle='--', linewidth=2, label=f'Mean = {np.mean(degrees):.1f}')
    ax1.set_xlabel('Degree (k)', fontsize=12)
    ax1.set_ylabel('Frequency', fontsize=12)
    ax1.set_title(f'{network_name}: Degree Distribution (Linear)', fontsize=14, fontweight='bold')
    ax1.legend()
    ax1.grid(alpha=0.3)
    
    # Log-log plot for power-law visualization
    ax2 = axes[1]
    unique_degrees = sorted([k for k in degree_counts.keys() if k > 0])
    degree_freq = [degree_counts[k] for k in unique_degrees]
    
    ax2.scatter(unique_degrees, degree_freq, s=80, alpha=0.6, color='steelblue', edgecolors='black')
    ax2.set_xscale('log')
    ax2.set_yscale('log')
    ax2.set_xlabel('Degree (k)', fontsize=12)
    ax2.set_ylabel('Number of Nodes', fontsize=12)
    ax2.set_title(f'{network_name}: Log-Log Degree Distribution', fontsize=14, fontweight='bold')
    ax2.grid(True, alpha=0.3, which='both')
    
    # Overlay an ordinary-least-squares slope on the log-log points for VISUALIZATION only.
    # This is NOT a power-law test: log-binned frequencies violate OLS assumptions and cannot
    # distinguish a power law from a log-normal. Use the MLE + likelihood-ratio test in
    # analyze_degree_distribution() to actually assess scale-free structure.
    if len(unique_degrees) > 2:
        log_k = np.log(unique_degrees)
        log_pk = np.log(degree_freq)
        coeffs = np.polyfit(log_k, log_pk, 1)
        slope = -coeffs[0]  # apparent log-log slope (NOT a validated power-law exponent)
        
        fit_line = np.exp(coeffs[1]) * np.array(unique_degrees) ** coeffs[0]
        ax2.plot(unique_degrees, fit_line, 'r--', linewidth=2, label=f'OLS slope (not a power-law test): {slope:.2f}')
        ax2.legend()
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
    
    plt.show()

# Example: Analyze PPI network from STRING database
# Load example human PPI network
def load_example_ppi_network():
    """
    Load example PPI network.
    For demonstration: Create scale-free network using Barabási-Albert model
    """
    # In practice, load from STRING, BioGRID, etc.
    # Here we simulate with scale-free model
    G = nx.barabasi_albert_graph(n=500, m=3, seed=42)  # 500 proteins, 3 edges per new node
    
    # Add protein names (in real analysis, use actual protein IDs)
    mapping = {i: f"PROTEIN_{i}" for i in G.nodes()}
    G = nx.relabel_nodes(G, mapping)
    
    return G

# Analyze
ppi_network = load_example_ppi_network()
stats = analyze_degree_distribution(ppi_network, "Human PPI Network")

print("=== Degree Distribution Analysis ===")
print(f"Mean degree: {stats['mean_degree']:.2f}")
print(f"Median degree: {stats['median_degree']:.2f}")
print(f"Max degree: {stats['max_degree']}")
print(f"Standard deviation: {stats['std_degree']:.2f}")
print(f"Number of hub proteins: {stats['num_hubs']}")
print(f"Power-law exponent (γ): {stats['power_law_gamma']:.2f}")
print(f"Is scale-free? {stats['is_scale_free']}")
print(f"Power law vs. log-normal (CSN test): R = {stats['loglik_ratio_pl_vs_lognormal']:.3f}, p = {stats['loglik_ratio_p']:.3f}")
print(f"\nHub threshold (mean + 2σ): {stats['hub_threshold']:.1f}")
print(f"Top 10 hubs: {sorted([(n, ppi_network.degree(n)) for n in stats['hub_nodes']], key=lambda x: x[1], reverse=True)[:10]}")

# Visualize
plot_degree_distribution(ppi_network, "Human PPI Network", save_path="degree_distribution.png")
