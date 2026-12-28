# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.4 Statistical Power Issues > Problem: Underpowered Studies
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

from statsmodels.stats.power import ttest_power
import matplotlib.pyplot as plt

def perform_power_analysis(effect_size, alpha=0.05, power=0.80):
    """
    Calculate required sample size for desired power
    """
    from statsmodels.stats.power import tt_ind_solve_power
    
    # Calculate required n
    n_required = tt_ind_solve_power(
        effect_size=effect_size,
        alpha=alpha,
        power=power,
        ratio=1.0,
        alternative='two-sided'
    )
    
    print("="*80)
    print("POWER ANALYSIS RESULTS")
    print("="*80)
    print(f"Effect size (Cohen's d): {effect_size}")
    print(f"Significance level (α): {alpha}")
    print(f"Desired power (1-β): {power}")
    print(f"\nRequired sample size per group: {int(np.ceil(n_required))}")
    print(f"Total sample size (2 groups): {int(np.ceil(n_required)) * 2}")
    
    # Show power curve
    fig, ax = plt.subplots(figsize=(10, 6))
    
    sample_sizes = np.arange(3, 50)
    powers = [ttest_power(effect_size, n, alpha) for n in sample_sizes]
    
    ax.plot(sample_sizes, powers, 'b-', linewidth=2, label='Power curve')
    ax.axhline(y=power, color='r', linestyle='--', label=f'Target power ({power})')
    ax.axvline(x=n_required, color='g', linestyle='--', 
               label=f'Required n ({int(np.ceil(n_required))})')
    
    ax.set_xlabel('Sample Size per Group', fontsize=12)
    ax.set_ylabel('Statistical Power', fontsize=12)
    ax.set_title(f'Power Analysis\nEffect Size = {effect_size}, α = {alpha}',
                 fontsize=14, fontweight='bold')
    ax.legend()
    ax.grid(alpha=0.3)
    ax.set_ylim(0, 1)
    
    plt.tight_layout()
    plt.savefig('power_analysis.png', dpi=300)
    
    print("\n✅ Power curve saved: power_analysis.png")
    
    return int(np.ceil(n_required))

# Example: Based on pilot data, expect Cohen's d = 0.8
n_required = perform_power_analysis(effect_size=0.8, alpha=0.05, power=0.80)
