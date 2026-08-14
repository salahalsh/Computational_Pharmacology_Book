# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.2 Methods for Causal Discovery > 8.2.2 Python Implementation: Granger Causality > Implementation 1: Univariate Granger Causality Test
# Source file: section_8_2_methods_causal_discovery.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from statsmodels.tsa.stattools import grangercausalitytests
from statsmodels.tsa.api import VAR
import warnings
warnings.filterwarnings('ignore')

def granger_causality_test(X, Y, max_lag=5, verbose=True):
    """
    Test whether X Granger-causes Y.
    
    Parameters
    ----------
    X : array-like
        Potential cause (time series)
    Y : array-like
        Effect (time series)
    max_lag : int
        Maximum number of lags to test
    verbose : bool
        Print detailed results
    
    Returns
    -------
    results_df : DataFrame
        Granger causality test results for each lag
    """
    print("\n" + "="*70)
    print("GRANGER CAUSALITY TEST: Does X → Y?")
    print("="*70)
    
    # Prepare data: combine into DataFrame
    data = pd.DataFrame({'Y': Y, 'X': X})
    
    # Perform Granger causality tests for lags 1 to max_lag
    gc_results = grangercausalitytests(data[['Y', 'X']], max_lag, verbose=False)
    
    # Extract results
    results = []
    for lag in range(1, max_lag + 1):
        test = gc_results[lag][0]
        # Extract F-test results (most common)
        f_test = test['ssr_ftest']
        f_stat = f_test[0]
        p_value = f_test[1]
        
        # Determine causality
        is_causal = p_value < 0.05
        
        results.append({
            'Lag': lag,
            'F-statistic': f'{f_stat:.3f}',
            'P-value': f'{p_value:.4f}',
            'Granger-causes?': '✓ YES' if is_causal else '✗ No'
        })
    
    results_df = pd.DataFrame(results)
    
    if verbose:
        print(f"\n📊 Test Results (α = 0.05):\n")
        print(results_df.to_string(index=False))
        
        print(f"\n💡 Interpretation:")
        print(f"  H₀: X does NOT Granger-cause Y")
        print(f"  H₁: X Granger-causes Y")
        print(f"  → Reject H₀ if p-value < 0.05")
        
        causal_lags = results_df[results_df['Granger-causes?'] == '✓ YES']
        if len(causal_lags) > 0:
            print(f"\n✓ X Granger-causes Y at lags: {causal_lags['Lag'].values}")
        else:
            print(f"\n✗ X does NOT Granger-cause Y at any lag")
    
    print("\n" + "="*70)
    
    return results_df

# Example: Gene regulation time series
print("\n=== Example 1: Gene X → Gene Y (Causal) ===")

# Simulate time series with X causing Y
np.random.seed(42)
n = 100
t = np.arange(n)

# X: oscillating gene expression
X = np.sin(0.1 * t) + np.random.normal(0, 0.2, n)

# Y: caused by X with lag 2
Y = np.zeros(n)
for i in range(2, n):
    Y[i] = 0.7 * X[i-2] + 0.3 * Y[i-1] + np.random.normal(0, 0.2)

# Test Granger causality
results_XY = granger_causality_test(X, Y, max_lag=5)

# Visualize
fig, axes = plt.subplots(2, 2, figsize=(14, 8))

# Time series
ax = axes[0, 0]
ax.plot(t, X, label='X (Gene A)', color='steelblue', linewidth=2)
ax.plot(t, Y, label='Y (Gene B)', color='indianred', linewidth=2)
ax.set_xlabel('Time', fontweight='bold')
ax.set_ylabel('Expression', fontweight='bold')
ax.set_title('Time Series: X → Y (with lag 2)', fontweight='bold')
ax.legend()
ax.grid(alpha=0.3)

# Lagged scatter
ax = axes[0, 1]
ax.scatter(X[:-2], Y[2:], alpha=0.6, s=30, c='purple')
ax.set_xlabel('X(t-2)', fontweight='bold')
ax.set_ylabel('Y(t)', fontweight='bold')
ax.set_title('Lagged Relationship', fontweight='bold')
ax.grid(alpha=0.3)

# P-value plot
ax = axes[1, 0]
lags = results_XY['Lag'].values
p_values = [float(p) for p in results_XY['P-value'].values]
ax.bar(lags, p_values, color='steelblue', edgecolor='black')
ax.axhline(0.05, color='red', linestyle='--', linewidth=2, label='α = 0.05')
ax.set_xlabel('Lag', fontweight='bold')
ax.set_ylabel('P-value', fontweight='bold')
ax.set_title('Granger Causality P-values', fontweight='bold')
ax.legend()
ax.grid(alpha=0.3, axis='y')

# Interpretation
ax = axes[1, 1]
ax.axis('off')
ax.text(0.5, 0.9, '🔬 Interpretation', ha='center', fontsize=14, fontweight='bold')
ax.text(0.1, 0.7, '✓ X Granger-causes Y:', fontsize=12, fontweight='bold', color='green')
ax.text(0.15, 0.6, '• P-value < 0.05 at lag 2', fontsize=10)
ax.text(0.15, 0.5, '• X(t-2) helps predict Y(t)', fontsize=10)
ax.text(0.15, 0.4, '• Suggests X → Y causality', fontsize=10)
ax.text(0.1, 0.2, '⚠️ Caution:', fontsize=12, fontweight='bold', color='orange')
ax.text(0.15, 0.1, '• NOT proof of true causation', fontsize=10)
ax.text(0.15, 0.0, '• Could be confounded by Z', fontsize=10)

plt.tight_layout()
plt.show()

# Example 2: No causality
print("\n\n=== Example 2: Gene X ⇏ Gene Y (Non-causal) ===")

# X and Y are independent
X_indep = np.sin(0.1 * t) + np.random.normal(0, 0.2, n)
Y_indep = np.cos(0.15 * t) + np.random.normal(0, 0.2, n)

results_indep = granger_causality_test(X_indep, Y_indep, max_lag=5)
