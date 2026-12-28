# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.6 Causal Inference Limitations and Best Practices > 8.6.4 Python Implementation: Sensitivity Analyses > Implementation 3: Leave-One-Out for Influential Outliers
# Source file: section_8_6_causal_inference_limitations.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def leave_one_out_sensitivity(beta_exposure, beta_outcome, se_exposure, se_outcome, snp_names=None):
    """
    Leave-one-out sensitivity analysis for MR.
    
    Check if individual SNPs drive results (outliers/pleiotropy).
    
    Parameters
    ----------
    beta_exposure, beta_outcome : array-like
        SNP effects
    se_exposure, se_outcome : array-like
        Standard errors
    snp_names : list, optional
        SNP identifiers
    
    Returns
    -------
    loo_results : DataFrame
        Leave-one-out estimates
    """
    print("\n" + "="*70)
    print("LEAVE-ONE-OUT SENSITIVITY ANALYSIS")
    print("="*70)
    
    beta_exposure = np.array(beta_exposure)
    beta_outcome = np.array(beta_outcome)
    se_exposure = np.array(se_exposure)
    se_outcome = np.array(se_outcome)
    
    if snp_names is None:
        snp_names = [f'SNP{i+1}' for i in range(len(beta_exposure))]
    
    n_snps = len(beta_exposure)
    
    # IVW estimate with all SNPs
    weights_all = (se_outcome**2 + (beta_outcome / beta_exposure)**2 * se_exposure**2)**-1
    beta_ivw_all = np.sum(weights_all * beta_exposure * beta_outcome) / np.sum(weights_all * beta_exposure**2)
    
    print(f"\n📊 Full Analysis:")
    print(f"  Number of SNPs: {n_snps}")
    print(f"  IVW estimate (all SNPs): {beta_ivw_all:.4f}")
    
    # Leave-one-out
    loo_results = []
    
    for i in range(n_snps):
        # Exclude SNP i
        mask = np.ones(n_snps, dtype=bool)
        mask[i] = False
        
        beta_x_loo = beta_exposure[mask]
        beta_y_loo = beta_outcome[mask]
        se_x_loo = se_exposure[mask]
        se_y_loo = se_outcome[mask]
        
        # IVW
        weights = (se_y_loo**2 + (beta_y_loo / beta_x_loo)**2 * se_x_loo**2)**-1
        beta_ivw = np.sum(weights * beta_x_loo * beta_y_loo) / np.sum(weights * beta_x_loo**2)
        
        # Difference from full estimate
        diff = beta_ivw - beta_ivw_all
        pct_change = 100 * diff / beta_ivw_all if beta_ivw_all != 0 else 0
        
        loo_results.append({
            'Excluded_SNP': snp_names[i],
            'Beta_LOO': beta_ivw,
            'Difference': diff,
            'Pct_Change': pct_change
        })
    
    loo_df = pd.DataFrame(loo_results)
    
    # Identify influential SNPs
    max_change = loo_df['Pct_Change'].abs().max()
    # 10% is an arbitrary mark, not a test. Applied to eight valid instruments
    # simulated as in the example below it flags at least one SNP in roughly one
    # run in five, so a flag is a prompt to look at that variant, not grounds to
    # drop it. Formal alternatives are Cochran's Q and MR-PRESSO's outlier test.
    INFLUENTIAL_PCT = 10.0
    influential = loo_df[loo_df['Pct_Change'].abs() > INFLUENTIAL_PCT]
    
    print(f"\n🎯 Sensitivity Results:")
    print(f"  Maximum change: {max_change:.1f}%")
    print(f"  Influential SNPs (>10% change): {len(influential)}")
    
    if len(influential) > 0:
        print(f"\n  ⚠️  Influential SNPs detected:")
        for _, row in influential.iterrows():
            print(f"    {row['Excluded_SNP']}: {row['Pct_Change']:+.1f}% change")
        print(f"\n  → Investigate these SNPs before trusting the estimate.")
        print(f"    A flag is not grounds for removal on its own: in the worked")
        print(f"    example below, one of the two flagged variants is the planted")
        print(f"    pleiotropic outlier and the other is a valid instrument.")
    else:
        print(f"\n  ✓ No influential SNPs detected")
        print(f"  → Results robust to individual SNPs")
    
    print("\n" + "="*70)
    
    return loo_df, beta_ivw_all

# Example: Leave-one-out sensitivity

# Seeded so the worked example is reproducible. Without this the simulated
# SNP effects are redrawn on every run and the output changes each time.
np.random.seed(42)
print("\n\n=== Example: Leave-One-Out Sensitivity ===")

# Simulate MR with one outlier. Note what the seeded run then shows: the
# planted outlier rs0000001 shifts the estimate 32.5% when dropped and is
# caught, but valid instrument rs0000008 shifts it 17.2% and is flagged too.
# The 10% mark finds the real outlier and one false alarm out of seven valid
# instruments, which is the honest lesson of the method.
n_snps = 8

# Most SNPs consistent
beta_exp = np.random.uniform(0.08, 0.12, n_snps)
beta_out = -0.3 * beta_exp + np.random.normal(0, 0.01, n_snps)

# One pleiotropic outlier
beta_out[0] += 0.05  # Direct effect

se_exp = np.full(n_snps, 0.01)
se_out = np.full(n_snps, 0.02)

snp_names = [f'rs{i:07d}' for i in range(1, n_snps + 1)]

loo_df, beta_full = leave_one_out_sensitivity(beta_exp, beta_out, se_exp, se_out, snp_names)

# Visualize
fig, ax = plt.subplots(figsize=(12, 6))

y_pos = np.arange(len(loo_df))
colors = ['red' if abs(pct) > 10 else 'steelblue' 
         for pct in loo_df['Pct_Change']]

bars = ax.barh(y_pos, loo_df['Pct_Change'], color=colors, alpha=0.7, edgecolor='black')

ax.axvline(0, color='black', linestyle='--', linewidth=2)
ax.axvline(-10, color='red', linestyle=':', linewidth=1.5, alpha=0.5)
ax.axvline(10, color='red', linestyle=':', linewidth=1.5, alpha=0.5)

ax.set_yticks(y_pos)
ax.set_yticklabels(loo_df['Excluded_SNP'])
ax.set_xlabel('Change in IVW Estimate (%)', fontweight='bold', fontsize=12)
ax.set_ylabel('Excluded SNP', fontweight='bold', fontsize=12)
ax.set_title('Leave-One-Out Sensitivity Analysis', fontweight='bold', fontsize=14)
ax.grid(axis='x', alpha=0.3)

# Annotate influential
for i, (_, row) in enumerate(loo_df.iterrows()):
    if abs(row['Pct_Change']) > 10:
        ax.text(row['Pct_Change'], i, f"  {row['Pct_Change']:+.1f}%",
               va='center', fontweight='bold', fontsize=10)

plt.tight_layout()
plt.show()
