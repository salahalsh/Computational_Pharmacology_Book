# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.2 Methods for Causal Discovery > 8.2.8 Python Implementation: Instrumental Variables > Implementation 5: Two-Stage Least Squares (2SLS)
# Source file: section_8_2_methods_causal_discovery.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

from statsmodels.sandbox.regression.gmm import IV2SLS
from scipy.stats import pearsonr

def instrumental_variable_analysis(Z, X, Y, instrument_name='Instrument'):
    """
    Perform instrumental variable analysis using 2SLS.
    
    Parameters
    ----------
    Z : array-like
        Instrumental variable (e.g., SNP)
    X : array-like
        Exposure (e.g., protein expression)
    Y : array-like
        Outcome (e.g., disease)
    instrument_name : str
        Name of instrument for display
    
    Returns
    -------
    causal_effect : float
        Estimated causal effect of X on Y
    """
    print("\n" + "="*70)
    print("INSTRUMENTAL VARIABLE ANALYSIS (2SLS)")
    print("="*70)
    
    # Check IV assumptions
    print(f"\n🔍 Checking IV Assumptions:\n")
    
    # 1. Relevance: Z associated with X
    r_ZX, p_ZX = pearsonr(Z, X)
    print(f"1. Relevance: Z ↔ X")
    print(f"   Correlation: r = {r_ZX:.3f}, p = {p_ZX:.4f}")
    if abs(r_ZX) > 0.1 and p_ZX < 0.05:
        print(f"   ✓ Instrument is relevant (F-stat would be > 10)")
    else:
        print(f"   ⚠️  WEAK INSTRUMENT! Results may be biased")
    
    # 2. Independence: Z ⊥ U (untestable, assume true)
    print(f"\n2. Independence: Z ⊥ Confounders")
    print(f"   ⚠️  UNTESTABLE assumption")
    print(f"   → Must be justified by study design (e.g., genetic randomization)")
    
    # 3. Exclusion: Z → Y only through X (untestable)
    r_ZY, p_ZY = pearsonr(Z, Y)
    print(f"\n3. Exclusion: Z affects Y ONLY through X")
    print(f"   Direct Z → Y correlation: r = {r_ZY:.3f}, p = {p_ZY:.4f}")
    print(f"   ⚠️  UNTESTABLE assumption (requires biological knowledge)")
    
    # Stage 1: X ~ Z
    print(f"\n📊 Stage 1: Predict X from Z")
    from sklearn.linear_model import LinearRegression
    
    Z_matrix = Z.reshape(-1, 1)
    X_matrix = X.reshape(-1, 1)
    Y_matrix = Y.reshape(-1, 1)
    
    stage1 = LinearRegression()
    stage1.fit(Z_matrix, X_matrix)
    X_pred = stage1.predict(Z_matrix)
    
    alpha_1 = stage1.coef_[0][0]
    r2_stage1 = stage1.score(Z_matrix, X_matrix)
    
    print(f"  X̂ = {stage1.intercept_[0]:.3f} + {alpha_1:.3f} × Z")
    print(f"  R² = {r2_stage1:.3f}")
    
    # Stage 2: Y ~ X̂
    print(f"\n📊 Stage 2: Regress Y on predicted X̂")
    stage2 = LinearRegression()
    stage2.fit(X_pred, Y_matrix)
    
    beta_1 = stage2.coef_[0][0]
    
    print(f"  Y = {stage2.intercept_[0]:.3f} + {beta_1:.3f} × X̂")
    print(f"  → Causal effect of X on Y: β = {beta_1:.3f}")
    
    # Wald estimator (alternative): ratio of COVARIANCES, not correlations.
    # Cov(Z,Y)/Cov(Z,X) equals the correlation ratio only when σ_X = σ_Y, so use covariances.
    cov_ZY = np.cov(Z, Y)[0, 1]
    cov_ZX = np.cov(Z, X)[0, 1]
    wald_estimator = cov_ZY / cov_ZX
    print(f"\n🔄 Wald Estimator:")
    print(f"  β = Cov(Z,Y) / Cov(Z,X) = {cov_ZY:.3f} / {cov_ZX:.3f} = {wald_estimator:.3f}")
    
    # Naive OLS (for comparison)
    print(f"\n⚠️  Comparison with Naive OLS (biased by confounding):")
    naive = LinearRegression()
    naive.fit(X_matrix, Y_matrix)
    naive_effect = naive.coef_[0][0]
    print(f"  Naive: Y ~ X → β = {naive_effect:.3f}")
    print(f"  IV (2SLS): β = {beta_1:.3f}")
    print(f"  Difference: {abs(naive_effect - beta_1):.3f} (bias from confounding)")
    
    print(f"\n💡 Interpretation:")
    print(f"  • 2SLS estimate: {beta_1:.3f}")
    print(f"  • This is the CAUSAL effect of X on Y")
    print(f"  • Free from unmeasured confounding (if assumptions hold)")
    
    print("\n" + "="*70)
    
    return beta_1

# Example: Mendelian Randomization
print("\n=== Example: Mendelian Randomization (SNP → Protein → Disease) ===")

np.random.seed(999)
n = 1000

# Unmeasured confounder (e.g., lifestyle, SES)
U = np.random.normal(0, 1, n)

# Genetic instrument: SNP (0, 1, 2 copies of risk allele)
# Independent of confounders (Mendelian randomization assumption)
Z_snp = np.random.binomial(2, 0.3, n)

# Protein expression (X) - caused by SNP and confounder
# SNP → Protein (effect = 0.5 per allele)
# U → Protein (confounding effect = 0.8)
X_protein = 10 + 0.5 * Z_snp + 0.8 * U + np.random.normal(0, 1, n)

# Disease risk (Y) - caused by Protein and confounder
# TRUE causal effect: Protein → Disease = 0.3
# U → Disease (confounding = 0.7)
Y_disease = 5 + 0.3 * X_protein + 0.7 * U + np.random.normal(0, 2, n)

# Perform IV analysis
causal_effect_iv = instrumental_variable_analysis(
    Z_snp, X_protein, Y_disease,
    instrument_name='SNP'
)

# Visualize
fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# SNP distribution
ax = axes[0, 0]
ax.hist(Z_snp, bins=3, edgecolor='black', color='steelblue')
ax.set_xlabel('SNP Genotype (0, 1, 2)', fontweight='bold')
ax.set_ylabel('Frequency', fontweight='bold')
ax.set_title('Instrumental Variable Distribution', fontweight='bold')
ax.grid(alpha=0.3, axis='y')

# Stage 1: Z → X
ax = axes[0, 1]
for genotype in [0, 1, 2]:
    mask = Z_snp == genotype
    ax.scatter(Z_snp[mask] + np.random.uniform(-0.1, 0.1, mask.sum()), 
              X_protein[mask], alpha=0.5, s=20, label=f'Genotype {genotype}')
ax.set_xlabel('SNP Genotype', fontweight='bold')
ax.set_ylabel('Protein Expression (X)', fontweight='bold')
ax.set_title('Stage 1: SNP → Protein', fontweight='bold')
ax.legend()
ax.grid(alpha=0.3)

# X → Y (naive vs IV)
ax = axes[1, 0]
ax.scatter(X_protein, Y_disease, alpha=0.3, s=20, c='gray', label='Data')
# Naive OLS line
from sklearn.linear_model import LinearRegression
naive_model = LinearRegression()
naive_model.fit(X_protein.reshape(-1, 1), Y_disease.reshape(-1, 1))
x_line = np.linspace(X_protein.min(), X_protein.max(), 100)
y_naive = naive_model.predict(x_line.reshape(-1, 1))
ax.plot(x_line, y_naive, 'r--', linewidth=2, label=f'Naive OLS (β={naive_model.coef_[0][0]:.2f})')
# IV line (using true causal effect for visualization)
y_iv = 5 + causal_effect_iv * x_line
ax.plot(x_line, y_iv, 'b-', linewidth=3, label=f'IV/2SLS (β={causal_effect_iv:.2f})')
ax.set_xlabel('Protein Expression (X)', fontweight='bold')
ax.set_ylabel('Disease Risk (Y)', fontweight='bold')
ax.set_title('Naive vs IV Estimates', fontweight='bold')
ax.legend()
ax.grid(alpha=0.3)

# Causal diagram
ax = axes[1, 1]
ax.text(0.5, 0.9, 'Causal Structure', ha='center', fontsize=14, fontweight='bold')

# Nodes
ax.text(0.2, 0.7, 'SNP\n(Z)', ha='center', fontsize=12, 
       bbox=dict(boxstyle='round', facecolor='lightblue'))
ax.text(0.5, 0.5, 'Protein\n(X)', ha='center', fontsize=12,
       bbox=dict(boxstyle='round', facecolor='lightgreen'))
ax.text(0.8, 0.5, 'Disease\n(Y)', ha='center', fontsize=12,
       bbox=dict(boxstyle='round', facecolor='lightcoral'))
ax.text(0.65, 0.2, 'Confounder\n(U)', ha='center', fontsize=12,
       bbox=dict(boxstyle='round', facecolor='lightgray'))

# Arrows
# Z → X
ax.annotate('', xy=(0.45, 0.55), xytext=(0.25, 0.65),
           arrowprops=dict(arrowstyle='->', lw=2, color='blue'))
ax.text(0.32, 0.62, '✓', fontsize=14, color='blue', fontweight='bold')

# X → Y
ax.annotate('', xy=(0.75, 0.5), xytext=(0.55, 0.5),
           arrowprops=dict(arrowstyle='->', lw=3, color='green'))
ax.text(0.65, 0.52, 'Causal', fontsize=10, fontweight='bold', color='green')

# U → X
ax.annotate('', xy=(0.48, 0.48), xytext=(0.62, 0.25),
           arrowprops=dict(arrowstyle='->', lw=2, color='red', linestyle='--'))

# U → Y
ax.annotate('', xy=(0.78, 0.48), xytext=(0.67, 0.25),
           arrowprops=dict(arrowstyle='->', lw=2, color='red', linestyle='--'))

ax.text(0.6, 0.35, 'Confounding', fontsize=10, style='italic', color='red')

# No Z → Y
ax.plot([0.2, 0.8], [0.7, 0.5], 'k--', alpha=0.2, linewidth=1)
ax.text(0.5, 0.62, '✗ No direct path', fontsize=9, style='italic', color='red')

ax.text(0.5, 0.05, f'True causal effect: 0.30\nIV estimate: {causal_effect_iv:.2f}', 
       ha='center', fontsize=10, fontweight='bold',
       bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.7))

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis('off')

plt.tight_layout()
plt.show()
