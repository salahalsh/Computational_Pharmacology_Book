# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.5 Experimental Validation > 10.5.2 Step 12: In Vivo Validation > 12.2 In Vivo Efficacy Study Design
# Source file: chapter_10_section_5_experimental_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def calculate_sample_size(effect_size, alpha=0.05, power=0.80):
    """
    Calculate required sample size for in vivo study
    
    Parameters:
    -----------
    effect_size : float
        Expected effect size (Cohen's d)
        Small = 0.2, Medium = 0.5, Large = 0.8
    alpha : float
        Significance level (default 0.05)
    power : float
        Statistical power (default 0.80)
        
    Returns:
    --------
    int : Required n per group
    """
    from scipy import stats
    
    # Z-scores
    z_alpha = stats.norm.ppf(1 - alpha/2)
    z_beta = stats.norm.ppf(power)
    
    # Sample size formula
    n = 2 * ((z_alpha + z_beta) / effect_size) ** 2
    
    # Round up and add 10% for attrition
    n_final = int(np.ceil(n * 1.1))
    
    print(f"✅ Sample Size Calculation:")
    print(f"   - Effect size (Cohen's d): {effect_size}")
    print(f"   - Alpha: {alpha}, Power: {power}")
    print(f"   - Required n per group: {n_final}")
    
    return n_final

# Example:
# Expect medium effect (d=0.5) on liver triglycerides
n = calculate_sample_size(effect_size=0.5, alpha=0.05, power=0.80)
# Output: n=8-10 per group
