# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.6 Causal Inference Limitations and Best Practices > 8.6.4 Python Implementation: Sensitivity Analyses > Implementation 2: Instrumental Variable Strength (F-statistic)
# Source file: section_8_6_causal_inference_limitations.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def calculate_f_statistic(beta_exposure, se_exposure, n_samples):
    """
    Calculate F-statistic for instrumental variable strength.
    
    Parameters
    ----------
    beta_exposure : array-like
        SNP effects on exposure
    se_exposure : array-like
        Standard errors
    n_samples : int
        Sample size
    
    Returns
    -------
    f_stat : float
        F-statistic for instrument strength
    """
    print("\n" + "="*70)
    print("INSTRUMENTAL VARIABLE STRENGTH")
    print("="*70)
    
    beta_exposure = np.array(beta_exposure)
    se_exposure = np.array(se_exposure)
    
    k = len(beta_exposure)  # Number of instruments
    
    # Calculate R² (approximation from summary statistics)
    # R² ≈ 2 × β² × MAF × (1 - MAF) / (2 × β² × MAF × (1 - MAF) + 2 × n × SE² × MAF × (1 - MAF))
    # Simplified: R² ≈ Σ(β²/SE²) / n
    
    # Chi-square statistics
    chi2_stats = (beta_exposure / se_exposure) ** 2
    
    # Approximate R² (assumes independent SNPs)
    r_squared = np.sum(chi2_stats) / n_samples
    
    # F-statistic
    f_stat = (n_samples - k - 1) / k * r_squared / (1 - r_squared)
    
    print(f"\n📊 Instrument Statistics:")
    print(f"  Number of instruments: {k}")
    print(f"  Sample size: {n_samples}")
    print(f"  Explained variance (R²): {r_squared:.4f} ({100*r_squared:.2f}%)")
    
    print(f"\n🎯 F-statistic: {f_stat:.2f}")
    
    print(f"\n💡 Interpretation:")
    # F = 10 is a convention, not a point at which the bias stops. Weak-instrument
    # bias grows smoothly as F falls and does not vanish above 10, and a high F
    # says nothing about independence or exclusion, neither of which the data can
    # check. The earlier version called the bias "negligible" above 10 and the
    # instruments "weak" only below 5, which is not what this chapter argues.
    if f_stat > 10:
        print(f"  ✓ Above the conventional F > 10")
        print(f"    Weak-instrument bias is small here but not zero, and instrument")
        print(f"    strength says nothing about independence or exclusion")
    elif f_stat > 5:
        print(f"  • Below the conventional F > 10 (5 < F ≤ 10)")
        print(f"    Appreciable weak-instrument bias; interpret cautiously")
    else:
        print(f"  ⚠️  Well below the convention (F ≤ 5)")
        print(f"    Substantial bias (toward null in two-sample MR; toward the observational estimate in one-sample MR), invalid MR")
        print(f"    → Use stronger instruments or larger sample")
    
    # Individual SNP strengths
    print(f"\n📈 Individual SNP Strengths:")
    for i, chi2 in enumerate(chi2_stats):
        print(f"  SNP {i+1}: χ² = {chi2:.2f} (F ≈ {chi2:.2f})")
    
    print("\n" + "="*70)
    
    return f_stat, r_squared

# Example: F-statistic for weak instruments
print("\n\n=== Example: Instrument Strength Assessment ===")

# Weak instruments scenario
n_samples = 10000
n_snps = 5

# Weak SNPs (small effects)
beta_weak = np.array([0.01, 0.015, 0.012, 0.008, 0.011])
se_weak = np.array([0.005, 0.005, 0.005, 0.005, 0.005])

f_weak, r2_weak = calculate_f_statistic(beta_weak, se_weak, n_samples)

# Strong instruments scenario
beta_strong = np.array([0.10, 0.12, 0.15, 0.11, 0.13])
se_strong = np.array([0.01, 0.01, 0.01, 0.01, 0.01])

print("\n" + "-"*70)
print("COMPARISON: STRONG INSTRUMENTS")
print("-"*70)

f_strong, r2_strong = calculate_f_statistic(beta_strong, se_strong, n_samples)
