# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.5 Step 18: Synergy and Multi-Target Effects > 18.2 Multi-Target Effect Quantification
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import matplotlib.pyplot as plt

def quantify_multitarget_effect(target_effects, network_connectivity):
    """
    Quantify overall effect considering multiple targets and network structure
    
    Parameters:
    -----------
    target_effects : dict
        Individual target effects: {target: effect_magnitude}
    network_connectivity : dict
        Network connections: {target: [connected_targets]}
        
    Returns:
    --------
    float : Integrated multi-target score
    """
    # Simple additive model with network weighting
    total_effect = 0
    
    for target, effect in target_effects.items():
        # Weight by network connectivity (hub targets have more influence)
        connectivity = len(network_connectivity.get(target, []))
        weight = 1 + (connectivity / 10)  # Normalize connectivity
        
        total_effect += effect * weight
    
    # Normalize by number of targets
    integrated_score = total_effect / len(target_effects)
    
    print(f"✅ Multi-Target Effect Analysis:")
    print(f"   - Targets affected: {len(target_effects)}")
    print(f"   - Integrated score: {integrated_score:.2f}")
    
    return integrated_score

def plot_multitarget_contribution(target_effects, network_connectivity):
    """
    Visualize contribution of each target to overall effect
    """
    contributions = []
    
    for target, effect in target_effects.items():
        connectivity = len(network_connectivity.get(target, []))
        weight = 1 + (connectivity / 10)
        contribution = effect * weight
        
        contributions.append({
            'target': target,
            'effect': effect,
            'connectivity': connectivity,
            'weight': weight,
            'contribution': contribution
        })
    
    contrib_df = pd.DataFrame(contributions).sort_values('contribution', ascending=True)
    
    fig, ax = plt.subplots(figsize=(10, 6))
    
    bars = ax.barh(contrib_df['target'], contrib_df['contribution'],
                    color='#4472C4', edgecolor='black', linewidth=1)
    
    # Color by connectivity
    colors = plt.cm.YlOrRd(contrib_df['connectivity'] / contrib_df['connectivity'].max())
    for bar, color in zip(bars, colors):
        bar.set_color(color)
    
    ax.set_xlabel('Weighted Contribution', fontsize=12, fontweight='bold')
    ax.set_ylabel('Target', fontsize=12, fontweight='bold')
    ax.set_title('Multi-Target Effect Contributions\n(Color intensity = Network connectivity)',
                 fontsize=14, fontweight='bold')
    ax.grid(axis='x', alpha=0.3)
    
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig('multitarget_contributions.png', dpi=300, bbox_inches='tight')
    
    return contrib_df, fig

# Example:
# target_effects = {
#     'AMPK': 2.5,
#     'INSR': 1.8,
#     'IRS1': 1.5,
#     'PI3K': 2.0,
#     'AKT1': 1.9
# }
# 
# connectivity = {
#     'AMPK': ['mTOR', 'ACC', 'SREBF1', 'PGC1A', 'PPARG'],  # 5 connections
#     'INSR': ['IRS1', 'IRS2', 'SHC1'],  # 3 connections
#     'IRS1': ['PI3K', 'GRB2'],  # 2 connections
#     'PI3K': ['AKT1', 'PDK1', 'mTOR'],  # 3 connections
#     'AKT1': ['mTOR', 'GSK3B', 'FOXO1', 'MDM2']  # 4 connections
# }
# 
# score = quantify_multitarget_effect(target_effects, connectivity)
# contrib_df, fig = plot_multitarget_contribution(target_effects, connectivity)
