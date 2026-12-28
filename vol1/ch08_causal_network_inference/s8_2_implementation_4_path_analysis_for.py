# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.2 Methods for Causal Discovery > 8.2.6 Python Implementation: Structural Equation Modeling > Implementation 4: Path Analysis for Mediation
# Source file: section_8_2_methods_causal_discovery.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from semopy import Model
import semopy

def mediation_analysis_sem(X, M, Y, var_names={'X': 'Treatment', 'M': 'Mediator', 'Y': 'Outcome'}):
    """
    Perform mediation analysis using SEM.
    
    Tests whether M mediates the effect of X on Y:
    X → M → Y (indirect)
    X → Y (direct)
    
    Parameters
    ----------
    X : array-like
        Treatment/exposure variable
    M : array-like
        Mediator variable
    Y : array-like
        Outcome variable
    var_names : dict
        Variable names for display
    
    Returns
    -------
    results : dict
        Direct, indirect, and total effects
    """
    print("\n" + "="*70)
    print("MEDIATION ANALYSIS: Structural Equation Modeling")
    print("="*70)
    
    # Prepare data
    data = pd.DataFrame({
        'X': X,
        'M': M,
        'Y': Y
    })
    
    # Specify SEM model
    # M ~ X (path a)
    # Y ~ M + X (paths b and c')
    model_spec = """
    M ~ a*X
    Y ~ b*M + c*X
    """
    
    print(f"\n🎯 Model:")
    print(f"  Path a: {var_names['X']} → {var_names['M']}")
    print(f"  Path b: {var_names['M']} → {var_names['Y']}")
    print(f"  Path c': {var_names['X']} → {var_names['Y']} (direct)")
    print(f"  Indirect: {var_names['X']} → {var_names['M']} → {var_names['Y']}")
    
    # Fit model
    model = Model(model_spec)
    model.fit(data)
    
    # Extract parameters
    params = model.inspect()
    
    # Get path coefficients
    path_a = params.loc[params['rval'] == 'a', 'Estimate'].values[0]
    path_b = params.loc[params['rval'] == 'b', 'Estimate'].values[0]
    path_c_prime = params.loc[params['rval'] == 'c', 'Estimate'].values[0]
    
    # Calculate effects
    indirect_effect = path_a * path_b
    direct_effect = path_c_prime
    total_effect = direct_effect + indirect_effect
    
    # Proportion mediated
    prop_mediated = indirect_effect / total_effect if total_effect != 0 else 0
    
    print(f"\n📊 Results:")
    print(f"  Path a ({var_names['X']} → {var_names['M']}): {path_a:.3f}")
    print(f"  Path b ({var_names['M']} → {var_names['Y']}): {path_b:.3f}")
    print(f"  Direct effect (c'): {direct_effect:.3f}")
    print(f"  Indirect effect (a × b): {indirect_effect:.3f}")
    print(f"  Total effect: {total_effect:.3f}")
    print(f"  Proportion mediated: {prop_mediated:.2%}")
    
    print(f"\n💡 Interpretation:")
    if abs(indirect_effect) > 0.05:
        print(f"  ✓ Significant mediation detected")
        print(f"  → {var_names['M']} mediates {prop_mediated:.0%} of {var_names['X']}→{var_names['Y']} effect")
    else:
        print(f"  ✗ No significant mediation")
    
    if abs(direct_effect) > 0.05:
        print(f"  → Direct effect remains ({var_names['X']} → {var_names['Y']})")
    else:
        print(f"  → Full mediation (no direct effect)")
    
    print("\n" + "="*70)
    
    results = {
        'path_a': path_a,
        'path_b': path_b,
        'direct_effect': direct_effect,
        'indirect_effect': indirect_effect,
        'total_effect': total_effect,
        'prop_mediated': prop_mediated
    }
    
    return results, model

# Example: Drug → Protein → Phenotype
print("\n=== Example: Mediation Analysis ===")

np.random.seed(789)
n = 300

# Drug treatment (X)
drug = np.random.binomial(1, 0.5, n)

# Protein expression (M) - mediator
# Caused by drug treatment
protein = 5 + 3 * drug + np.random.normal(0, 1, n)

# Disease phenotype (Y) - outcome
# Caused by both drug (weak direct) and protein (strong mediation)
phenotype = 10 + 0.5 * drug + 2 * protein + np.random.normal(0, 2, n)

# Perform mediation analysis
results, fitted_model = mediation_analysis_sem(
    drug, protein, phenotype,
    var_names={'X': 'Drug', 'M': 'Protein', 'Y': 'Phenotype'}
)

# Visualize path diagram
fig, ax = plt.subplots(figsize=(12, 6))

# Nodes
ax.text(0.1, 0.5, 'Drug\n(X)', ha='center', va='center', fontsize=14, fontweight='bold',
       bbox=dict(boxstyle='round', facecolor='lightblue', edgecolor='black', linewidth=2))
ax.text(0.5, 0.8, 'Protein\n(M)', ha='center', va='center', fontsize=14, fontweight='bold',
       bbox=dict(boxstyle='round', facecolor='lightgreen', edgecolor='black', linewidth=2))
ax.text(0.9, 0.5, 'Phenotype\n(Y)', ha='center', va='center', fontsize=14, fontweight='bold',
       bbox=dict(boxstyle='round', facecolor='lightcoral', edgecolor='black', linewidth=2))

# Arrows
# X → M
ax.annotate('', xy=(0.45, 0.75), xytext=(0.15, 0.55),
           arrowprops=dict(arrowstyle='->', lw=3, color='black'))
ax.text(0.25, 0.68, f'a = {results["path_a"]:.2f}', fontsize=12, fontweight='bold')

# M → Y
ax.annotate('', xy=(0.85, 0.55), xytext=(0.55, 0.75),
           arrowprops=dict(arrowstyle='->', lw=3, color='black'))
ax.text(0.72, 0.68, f'b = {results["path_b"]:.2f}', fontsize=12, fontweight='bold')

# X → Y (direct)
ax.annotate('', xy=(0.85, 0.5), xytext=(0.15, 0.5),
           arrowprops=dict(arrowstyle='->', lw=2, color='red', linestyle='--'))
ax.text(0.5, 0.4, f"c' = {results['direct_effect']:.2f}", fontsize=12, 
       fontweight='bold', color='red')

# Effects summary
ax.text(0.5, 0.1, f"Indirect: {results['indirect_effect']:.2f}  |  " + 
       f"Total: {results['total_effect']:.2f}  |  " +
       f"Mediated: {results['prop_mediated']:.1%}", 
       ha='center', fontsize=12, fontweight='bold',
       bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.5))

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_title('Mediation Path Diagram', fontsize=16, fontweight='bold')
ax.axis('off')

plt.tight_layout()
plt.show()
