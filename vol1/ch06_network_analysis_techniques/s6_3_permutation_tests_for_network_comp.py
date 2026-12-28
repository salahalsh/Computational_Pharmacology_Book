# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.3 Network Comparison and Differential Analysis > 6.3.4 Statistical Testing of Network Differences > Permutation Tests for Network Comparison
# Source file: section_6_3_network_comparison_differential.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

def permutation_test_network_difference(G_disease, G_healthy, n_permutations=1000, stat='num_differential_edges'):
    """
    Degree-preserving permutation test for network-difference significance.

    Null hypothesis (H0): the disease and healthy networks are two INDEPENDENT graphs
    that share only their degree sequences-their edges are otherwise placed at random.
    Under H0 the two networks share no more structure than chance, so the number of
    differential (gained + lost) edges is LARGE. A biologically derived disease network
    that is a perturbation of the healthy one keeps most of its edges, so the OBSERVED
    differential count is SMALL and falls in the LOWER tail of the null. We therefore
    report a lower-tail p-value, p = P(null <= observed), which answers: "do the two
    networks share significantly MORE structure than expected by chance?"

    Note: the earlier version drew both permuted node sets from index 0 of the SAME
    shuffled list, so the two groups were nearly identical and the null had no clean
    interpretation. Here we instead randomize each network independently while preserving
    its degree sequence (double-edge swaps), which is a well-defined, degree-matched null.

    Args:
        G_disease: Disease network
        G_healthy: Healthy network
        n_permutations: Number of permutations
        stat: Statistic to test. 'num_differential_edges' is the intended statistic for
              this degree-preserving null. 'avg_delta_degree' is degenerate here because
              double-edge swaps hold every node's degree fixed (per-node ΔDegree is
              unchanged), so use a label-swapping null for degree-based statistics instead.

    Returns:
        p-value and null distribution
    """
    # Observed statistic
    if stat == 'num_differential_edges':
        edge_diff = compare_networks_edge_based(G_disease, G_healthy)
        observed_stat = edge_diff['summary']['num_gained'] + edge_diff['summary']['num_lost']
    elif stat == 'avg_delta_degree':
        diff_conn = differential_connectivity_analysis(G_disease, G_healthy)
        observed_stat = np.mean([abs(d['delta_degree']) for d in diff_conn])

    # Null distribution: independently randomize each network while PRESERVING its degree
    # sequence via double-edge swaps. The two randomized graphs never reuse a shared node
    # labeling for both draws, so they are genuinely independent under H0.
    null_distribution = []

    for i in range(n_permutations):
        G_perm_disease = G_disease.copy()
        G_perm_healthy = G_healthy.copy()

        # ~10x edges swaps gives a well-mixed degree-preserving randomization
        n_swap_d = 10 * G_perm_disease.number_of_edges()
        n_swap_h = 10 * G_perm_healthy.number_of_edges()
        try:
            nx.double_edge_swap(G_perm_disease, nswap=n_swap_d, max_tries=n_swap_d * 10)
            nx.double_edge_swap(G_perm_healthy, nswap=n_swap_h, max_tries=n_swap_h * 10)
        except nx.NetworkXError:
            # Too few eligible edges to swap in this draw; skip it
            continue

        # Calculate statistic
        if stat == 'num_differential_edges':
            perm_diff = compare_networks_edge_based(G_perm_disease, G_perm_healthy)
            perm_stat = perm_diff['summary']['num_gained'] + perm_diff['summary']['num_lost']
        elif stat == 'avg_delta_degree':
            perm_conn = differential_connectivity_analysis(G_perm_disease, G_perm_healthy)
            perm_stat = np.mean([abs(d['delta_degree']) for d in perm_conn])

        null_distribution.append(perm_stat)

    # Lower-tail p-value: how often does the degree-matched null produce AS LITTLE
    # difference as observed? Small p => the networks share more structure than chance.
    p_value = np.sum(np.array(null_distribution) <= observed_stat) / len(null_distribution)

    return {
        'observed': observed_stat,
        'null_distribution': null_distribution,
        'p_value': p_value,
        'statistic': stat
    }

# Run permutation test
print("\n=== Permutation Test for Network Differences ===")
print("Testing significance of differential edges...")

perm_result = permutation_test_network_difference(G_disease, G_healthy, n_permutations=1000, 
                                                   stat='num_differential_edges')

print(f"\nObserved differential edges: {perm_result['observed']}")
print(f"Null distribution mean: {np.mean(perm_result['null_distribution']):.2f}")
print(f"Null distribution std: {np.std(perm_result['null_distribution']):.2f}")
print(f"P-value: {perm_result['p_value']:.4f}")

if perm_result['p_value'] < 0.05:
    print("✓ The two networks share significantly MORE structure than the degree-preserving null (p < 0.05)")
else:
    print("✗ The shared structure is not greater than expected under the degree-preserving null")

def plot_permutation_test(perm_result):
    """
    Visualize permutation test results.
    """
    plt.figure(figsize=(10, 6))
    
    # Histogram of null distribution
    plt.hist(perm_result['null_distribution'], bins=30, alpha=0.7, color='gray',
             edgecolor='black', label='Null distribution')
    
    # Observed value
    plt.axvline(perm_result['observed'], color='red', linewidth=3, linestyle='--',
                label=f"Observed ({perm_result['observed']})")
    
    # 5th percentile (lower-tail reference: observed below this => shares more structure than chance)
    percentile_5 = np.percentile(perm_result['null_distribution'], 5)
    plt.axvline(percentile_5, color='blue', linewidth=2, linestyle=':',
                label=f"5th percentile ({percentile_5:.1f})")
    
    plt.xlabel('Test Statistic', fontsize=12)
    plt.ylabel('Frequency', fontsize=12)
    plt.title(f'Permutation Test: {perm_result["statistic"]}\n(p = {perm_result["p_value"]:.4f})',
              fontsize=14, fontweight='bold')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()

plot_permutation_test(perm_result)
