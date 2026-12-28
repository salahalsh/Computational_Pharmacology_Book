# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.4 Statistical Power Issues > Problem: Multiple Testing Without Correction
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from statsmodels.stats.multitest import multipletests

def correct_multiple_testing(p_values, method='fdr_bh', alpha=0.05):
    """
    Apply multiple testing correction
    """
    # Correct p-values
    rejected, p_corrected, alphacSidak, alphacBonf = multipletests(
        p_values, alpha=alpha, method=method
    )
    
    # Create results dataframe
    results = pd.DataFrame({
        'p_value': p_values,
        'p_adjusted': p_corrected,
        'significant': rejected
    })
    
    print("="*80)
    print(f"MULTIPLE TESTING CORRECTION ({method.upper()})")
    print("="*80)
    print(f"Total tests: {len(p_values)}")
    print(f"Significance threshold: α = {alpha}")
    print(f"\nUncorrected:")
    print(f"  Significant: {(p_values < alpha).sum()}")
    print(f"  Expected false positives: {len(p_values) * alpha:.1f}")
    print(f"\nCorrected:")
    print(f"  Significant: {rejected.sum()}")
    print(f"  Controlled FDR: {alpha}")
    print("="*80)
    
    # Show effect of correction
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    
    # Before correction
    ax1 = axes[0]
    ax1.hist(p_values, bins=50, edgecolor='black', alpha=0.7)
    ax1.axvline(alpha, color='r', linestyle='--', linewidth=2, 
                label=f'α = {alpha}')
    ax1.set_xlabel('P-value', fontsize=12)
    ax1.set_ylabel('Frequency', fontsize=12)
    ax1.set_title('Before Correction\n' + 
                  f'{(p_values < alpha).sum()} significant',
                  fontsize=13, fontweight='bold')
    ax1.legend()
    
    # After correction
    ax2 = axes[1]
    ax2.hist(p_corrected, bins=50, edgecolor='black', alpha=0.7, color='orange')
    ax2.axvline(alpha, color='r', linestyle='--', linewidth=2,
                label=f'α = {alpha}')
    ax2.set_xlabel('Adjusted P-value', fontsize=12)
    ax2.set_ylabel('Frequency', fontsize=12)
    ax2.set_title('After Correction\n' +
                  f'{rejected.sum()} significant',
                  fontsize=13, fontweight='bold')
    ax2.legend()
    
    plt.tight_layout()
    plt.savefig('multiple_testing_correction.png', dpi=300)
    print("\n✅ Visualization saved: multiple_testing_correction.png")
    
    return results

# Example
p_values = np.random.beta(0.5, 5, 1000)  # Simulated p-values
results = correct_multiple_testing(p_values, method='fdr_bh', alpha=0.05)
