# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.1 Correlation vs. Causation in Biological Networks > 8.1.5 Python Implementations: Detecting Confounding > Implementation 2: Testing for Confounding
# Source file: section_8_1_correlation_vs_causation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from scipy.stats import pearsonr

import numpy as np
import pandas as pd

def test_for_confounding(X, Y, Z_candidates, alpha=0.05):
    """
    Test whether Z variables confound the X-Y relationship.
    
    Method: Compare correlation before and after controlling for Z.
    
    Parameters
    ----------
    X : array-like
        Exposure variable
    Y : array-like
        Outcome variable
    Z_candidates : dict
        Dictionary of potential confounders {name: array}
    alpha : float
        Significance level for testing
    
    Returns
    -------
    results : DataFrame
        Confounding test results for each candidate
    """
    from scipy.stats import linregress
    
    print("\n" + "="*70)
    print("CONFOUNDING ANALYSIS")
    print("="*70)
    
    # Original X-Y correlation
    r_XY, p_XY = pearsonr(X, Y)
    
    print(f"\n📊 Original Correlation:")
    print(f"  X ↔ Y: r = {r_XY:.3f}, p = {p_XY:.2e}")
    
    results = []
    
    for z_name, Z in Z_candidates.items():
        # Correlation of Z with X and Y
        r_ZX, p_ZX = pearsonr(Z, X)
        r_ZY, p_ZY = pearsonr(Z, Y)
        
        # Partial correlation: X ↔ Y | Z
        # Residualize X and Y against Z
        X_resid = X - linregress(Z, X).intercept - linregress(Z, X).slope * Z
        Y_resid = Y - linregress(Z, Y).intercept - linregress(Z, Y).slope * Z
        
        r_XY_partial, p_XY_partial = pearsonr(X_resid, Y_resid)
        
        # Change in correlation
        change = abs(r_XY - r_XY_partial)
        pct_change = change / abs(r_XY) * 100 if r_XY != 0 else 0
        
        # Confounding criteria:
        # 1. Z associated with X (p < alpha)
        # 2. Z associated with Y (p < alpha)
        # 3. Partial correlation substantially reduced (>10% change)
        
        is_confounder = (p_ZX < alpha) and (p_ZY < alpha) and (pct_change > 10)
        
        results.append({
            'Confounder': z_name,
            'Z ↔ X': f'r={r_ZX:.3f}, p={p_ZX:.2e}',
            'Z ↔ Y': f'r={r_ZY:.3f}, p={p_ZY:.2e}',
            'X ↔ Y | Z': f'r={r_XY_partial:.3f}',
            'Change': f'{change:.3f} ({pct_change:.1f}%)',
            'Confounder?': '✓ YES' if is_confounder else '✗ No'
        })
    
    results_df = pd.DataFrame(results)
    
    print(f"\n🔍 Confounding Test Results:")
    print(results_df.to_string(index=False))
    
    print(f"\n💡 Interpretation:")
    print(f"  This screen flags CANDIDATE confounders only. A variable Z passes if:")
    print(f"  1. Z is associated with X (exposure)")
    print(f"  2. Z is associated with Y (outcome)")
    print(f"  3. Controlling for Z reduces X-Y correlation >10%")
    print(f"\n⚠️  These three conditions cannot distinguish a confounder from a")
    print(f"  COLLIDER or a MEDIATOR. A collider (X → Z ← Y) is also associated")
    print(f"  with both X and Y and shifts the estimate, yet adjusting for it")
    print(f"  INDUCES bias (recall the collider example in Section 8.1.2). A")
    print(f"  mediator (X → Z → Y) lies ON the causal path, so adjusting removes")
    print(f"  the very effect of interest. True confounding adjustment requires a")
    print(f"  variable that is a COMMON CAUSE of X and Y, identified from the DAG /")
    print(f"  temporal order (backdoor criterion), not from association alone.")
    
    confounders = results_df[results_df['Confounder?'] == '✓ YES']
    if len(confounders) > 0:
        print(f"\n⚠️  Identified Confounders:")
        for confounder in confounders['Confounder'].values:
            print(f"  • {confounder}")
    else:
        print(f"\n✓ No confounding detected")
    
    print("\n" + "="*70)
    
    return results_df

# Example usage
print("\n=== Example: Testing for Confounding ===")

# Generate data
n = 500
Z_obesity = np.random.uniform(0, 100, n)
Z_age = np.random.uniform(30, 80, n)
Z_random = np.random.normal(0, 1, n)  # Non-confounder

X_inflammation = 0.8 * Z_obesity + 0.3 * Z_age + np.random.normal(0, 10, n)
Y_cvd_risk = 0.7 * Z_obesity + 0.5 * Z_age + np.random.normal(0, 10, n)

# Test for confounding
Z_candidates = {
    'Obesity': Z_obesity,
    'Age': Z_age,
    'Random Variable': Z_random
}

confounding_results = test_for_confounding(X_inflammation, Y_cvd_risk, Z_candidates)
