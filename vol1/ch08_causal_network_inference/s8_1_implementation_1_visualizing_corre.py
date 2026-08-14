# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.1 Correlation vs. Causation in Biological Networks > 8.1.5 Python Implementations: Detecting Confounding > Implementation 1: Visualizing Correlation vs. Causation
# Source file: section_8_1_correlation_vs_causation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import pearsonr
import warnings
warnings.filterwarnings('ignore')

def simulate_confounding_example():
    """
    Simulate a confounding scenario to illustrate correlation ≠ causation.
    
    Scenario:
    - Z (confounder): Obesity level (0-100)
    - X: Inflammatory marker expression (caused by Z)
    - Y: Cardiovascular disease risk (caused by Z, NOT by X)
    
    Result:
    - X and Y are correlated (due to Z)
    - But X does NOT cause Y
    """
    print("\n" + "="*70)
    print("SIMULATION: Correlation without Causation (Confounding)")
    print("="*70)
    
    # Sample size
    n = 1000
    
    # Confounder: Obesity level
    Z = np.random.uniform(0, 100, n)
    
    # X: Inflammatory marker (caused by obesity)
    # X = 0.8 * Z + noise
    X = 0.8 * Z + np.random.normal(0, 10, n)
    
    # Y: CVD risk (caused by obesity, NOT by inflammation)
    # Y = 0.7 * Z + noise
    Y = 0.7 * Z + np.random.normal(0, 10, n)
    
    # Calculate correlations
    r_XY, p_XY = pearsonr(X, Y)
    r_XZ, p_XZ = pearsonr(X, Z)
    r_YZ, p_YZ = pearsonr(Y, Z)
    
    print(f"\n📊 Correlation Matrix:")
    print(f"  X (Inflammation) ↔ Y (CVD Risk): r = {r_XY:.3f}, p = {p_XY:.2e}")
    print(f"  X (Inflammation) ↔ Z (Obesity):  r = {r_XZ:.3f}, p = {p_XZ:.2e}")
    print(f"  Y (CVD Risk) ↔ Z (Obesity):      r = {r_YZ:.3f}, p = {p_YZ:.2e}")
    
    print(f"\n💡 Interpretation:")
    print(f"  • X and Y are STRONGLY correlated (r = {r_XY:.3f})")
    print(f"  • BUT: X does NOT cause Y!")
    print(f"  • Both X and Y are caused by Z (obesity)")
    print(f"  • This is CONFOUNDING")
    
    # Partial correlation (controlling for Z)
    from scipy.stats import linregress
    
    # Residualize X and Y against Z
    X_resid = X - linregress(Z, X).intercept - linregress(Z, X).slope * Z
    Y_resid = Y - linregress(Z, Y).intercept - linregress(Z, Y).slope * Z
    
    r_XY_partial, p_XY_partial = pearsonr(X_resid, Y_resid)
    
    print(f"\n🔍 Partial Correlation (controlling for Z):")
    print(f"  X ↔ Y | Z: r = {r_XY_partial:.3f}, p = {p_XY_partial:.3f}")
    print(f"  → Correlation DISAPPEARS after controlling for confounder!")
    
    # Visualization
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    
    # Row 1: Raw correlations
    ax = axes[0, 0]
    ax.scatter(Z, X, alpha=0.5, s=20, c='steelblue')
    ax.set_xlabel('Z (Obesity)', fontweight='bold')
    ax.set_ylabel('X (Inflammation)', fontweight='bold')
    ax.set_title(f'Z → X\n(r = {r_XZ:.3f})', fontweight='bold')
    ax.grid(alpha=0.3)
    
    ax = axes[0, 1]
    ax.scatter(Z, Y, alpha=0.5, s=20, c='indianred')
    ax.set_xlabel('Z (Obesity)', fontweight='bold')
    ax.set_ylabel('Y (CVD Risk)', fontweight='bold')
    ax.set_title(f'Z → Y\n(r = {r_YZ:.3f})', fontweight='bold')
    ax.grid(alpha=0.3)
    
    ax = axes[0, 2]
    ax.scatter(X, Y, alpha=0.5, s=20, c='purple')
    ax.set_xlabel('X (Inflammation)', fontweight='bold')
    ax.set_ylabel('Y (CVD Risk)', fontweight='bold')
    ax.set_title(f'X ↔ Y\n(r = {r_XY:.3f}) ⚠️ SPURIOUS!', fontweight='bold')
    ax.grid(alpha=0.3)
    
    # Row 2: Causal diagram + residual plot
    ax = axes[1, 0]
    ax.text(0.5, 0.8, 'Causal Structure:', ha='center', fontsize=14, fontweight='bold')
    ax.text(0.5, 0.6, 'Z (Obesity)', ha='center', fontsize=12, 
            bbox=dict(boxstyle='round', facecolor='lightgray'))
    ax.annotate('', xy=(0.3, 0.4), xytext=(0.45, 0.55), 
                arrowprops=dict(arrowstyle='->', lw=2, color='black'))
    ax.annotate('', xy=(0.7, 0.4), xytext=(0.55, 0.55), 
                arrowprops=dict(arrowstyle='->', lw=2, color='black'))
    ax.text(0.3, 0.3, 'X (Inflammation)', ha='center', fontsize=12,
            bbox=dict(boxstyle='round', facecolor='lightblue'))
    ax.text(0.7, 0.3, 'Y (CVD Risk)', ha='center', fontsize=12,
            bbox=dict(boxstyle='round', facecolor='lightcoral'))
    ax.plot([0.35, 0.65], [0.3, 0.3], 'k--', lw=2, alpha=0.3)
    ax.text(0.5, 0.25, 'Spurious Correlation', ha='center', fontsize=10, style='italic')
    ax.text(0.5, 0.05, '(No Causal Link!)', ha='center', fontsize=10, 
            fontweight='bold', color='red')
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis('off')
    
    ax = axes[1, 1]
    ax.scatter(X_resid, Y_resid, alpha=0.5, s=20, c='green')
    ax.set_xlabel('X (residual after removing Z)', fontweight='bold')
    ax.set_ylabel('Y (residual after removing Z)', fontweight='bold')
    ax.set_title(f'Partial Correlation\n(r = {r_XY_partial:.3f}) ✓ NO CORRELATION!', 
                fontweight='bold')
    ax.grid(alpha=0.3)
    ax.axhline(0, color='k', linestyle='--', alpha=0.3)
    ax.axvline(0, color='k', linestyle='--', alpha=0.3)
    
    ax = axes[1, 2]
    ax.axis('off')
    ax.text(0.5, 0.9, '🔬 Clinical Implication', ha='center', fontsize=14, fontweight='bold')
    ax.text(0.1, 0.7, '❌ WRONG Conclusion:', fontsize=12, fontweight='bold', color='red')
    ax.text(0.15, 0.6, 'Targeting inflammation (X)\nwill reduce CVD risk (Y)', fontsize=10)
    ax.text(0.1, 0.4, '✓ CORRECT Conclusion:', fontsize=12, fontweight='bold', color='green')
    ax.text(0.15, 0.3, 'X and Y are both effects of Z\nTarget obesity, not inflammation', fontsize=10)
    ax.text(0.1, 0.1, '💊 Drug Development:', fontsize=12, fontweight='bold', color='blue')
    ax.text(0.15, 0.0, 'Anti-inflammatory drugs will\nFAIL in CVD trials!', fontsize=10)
    
    plt.tight_layout()
    plt.show()
    
    print("\n" + "="*70)
    
    return {'Z': Z, 'X': X, 'Y': Y}

# Run simulation
data = simulate_confounding_example()
