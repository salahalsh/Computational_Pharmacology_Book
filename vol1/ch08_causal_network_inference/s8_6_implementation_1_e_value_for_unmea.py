# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.6 Causal Inference Limitations and Best Practices > 8.6.4 Python Implementation: Sensitivity Analyses > Implementation 1: E-value for Unmeasured Confounding
# Source file: section_8_6_causal_inference_limitations.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

def calculate_evalue(observed_rr, ci_lower=None):
    """
    Calculate E-value for unmeasured confounding.
    
    E-value: minimum strength of confounder association (RR scale) 
    to explain away observed association.
    
    Parameters
    ----------
    observed_rr : float
        Observed risk ratio (or odds ratio if rare outcome)
    ci_lower : float, optional
        Lower bound of 95% CI (to calculate E-value for CI)
    
    Returns
    -------
    results : dict
        E-value for point estimate and CI
    """
    print("\n" + "="*70)
    print("E-VALUE FOR UNMEASURED CONFOUNDING")
    print("="*70)
    
    # E-value formula
    if observed_rr >= 1:
        evalue_point = observed_rr + np.sqrt(observed_rr * (observed_rr - 1))
    else:
        # For protective effects (RR < 1), use 1/RR
        rr_inv = 1 / observed_rr
        evalue_point = rr_inv + np.sqrt(rr_inv * (rr_inv - 1))
    
    print(f"\n📊 Observed Association:")
    print(f"  Risk Ratio: {observed_rr:.3f}")
    
    # E-value for CI
    if ci_lower is not None:
        if observed_rr >= 1:
            # For positive associations
            if ci_lower >= 1:
                evalue_ci = ci_lower + np.sqrt(ci_lower * (ci_lower - 1))
            else:
                evalue_ci = 1.0  # CI crosses null
        else:
            # For protective effects
            if ci_lower < 1:
                ci_inv = 1 / observed_rr  # Use upper bound (1/lower for protective)
                evalue_ci = ci_inv + np.sqrt(ci_inv * (ci_inv - 1))
            else:
                evalue_ci = 1.0
        
        print(f"  95% CI Lower Bound: {ci_lower:.3f}")
    
    print(f"\n🎯 E-value Results:")
    print(f"  E-value (point): {evalue_point:.2f}")
    
    if ci_lower is not None:
        print(f"  E-value (CI): {evalue_ci:.2f}")
    
    print(f"\n💡 Interpretation:")
    print(f"  An unmeasured confounder would need:")
    print(f"    - RR ≥ {evalue_point:.2f} with BOTH exposure AND outcome")
    print(f"    - To fully explain away the observed association")
    
    if evalue_point >= 3:
        print(f"\n  ✓ Strong robustness (E-value ≥ 3)")
        print(f"    Unlikely to be fully explained by unmeasured confounding")
    elif evalue_point >= 2:
        print(f"\n  • Moderate robustness (2 ≤ E-value < 3)")
        print(f"    Moderate confounding could explain association")
    else:
        print(f"\n  ⚠️  Weak robustness (E-value < 2)")
        print(f"    Modest confounding could explain association")
    
    print("\n" + "="*70)
    
    return {
        'observed_rr': observed_rr,
        'evalue_point': evalue_point,
        'evalue_ci': evalue_ci if ci_lower is not None else None
    }

# Example: E-value calculation
print("\n=== Example: E-value for Unmeasured Confounding ===")

# Scenario: Protein X associated with Disease Y
observed_or = 2.5  # Odds ratio from observational study
ci_lower = 1.8
ci_upper = 3.5

result = calculate_evalue(observed_or, ci_lower=ci_lower)

# Visualize
fig, ax = plt.subplots(figsize=(10, 6))

# Confounding strength scenarios
confounder_rr = np.linspace(1, 5, 100)
# Minimum RR with exposure needed to explain away OR, given RR with outcome
min_rr_exposure = observed_or / confounder_rr

ax.fill_between(confounder_rr, min_rr_exposure, 5, 
               alpha=0.3, color='red', 
               label='Confounding strong enough to explain away association')

ax.plot([1, 5], [observed_or, observed_or], 'k--', linewidth=2, 
       label=f'Observed OR={observed_or}')

# E-value point
ax.plot([result['evalue_point'], result['evalue_point']], [1, 5], 
       'r-', linewidth=3, label=f"E-value={result['evalue_point']:.2f}")

ax.set_xlabel('Confounder RR with Outcome', fontweight='bold', fontsize=12)
ax.set_ylabel('Confounder RR with Exposure', fontweight='bold', fontsize=12)
ax.set_title('E-value: Unmeasured Confounding Sensitivity', fontweight='bold', fontsize=14)
ax.legend()
ax.grid(alpha=0.3)
ax.set_xlim([1, 5])
ax.set_ylim([1, 5])

plt.tight_layout()
plt.show()
