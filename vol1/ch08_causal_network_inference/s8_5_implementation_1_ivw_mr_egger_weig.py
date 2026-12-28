# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.5 Mendelian Randomization for Drug Target Validation > 8.5.5 Python Implementation: Two-Sample MR Analysis > Implementation 1: IVW, MR-Egger, Weighted Median
# Source file: section_8_5_mendelian_randomization.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from scipy.optimize import minimize
import warnings
warnings.filterwarnings('ignore')

class MendelianRandomization:
    """
    Two-sample Mendelian Randomization analysis.
    
    Implements:
    - Inverse Variance Weighted (IVW)
    - MR-Egger
    - Weighted Median
    """
    
    def __init__(self, beta_exposure, beta_outcome, se_exposure, se_outcome, snp_names=None):
        """
        Parameters
        ----------
        beta_exposure : array-like
            SNP effects on exposure (e.g., protein level)
        beta_outcome : array-like
            SNP effects on outcome (e.g., disease)
        se_exposure : array-like
            Standard errors for exposure effects
        se_outcome : array-like
            Standard errors for outcome effects
        snp_names : list, optional
            SNP identifiers
        """
        self.beta_x = np.array(beta_exposure)
        self.beta_y = np.array(beta_outcome)
        self.se_x = np.array(se_exposure)
        self.se_y = np.array(se_outcome)
        
        if snp_names is None:
            self.snp_names = [f'SNP{i+1}' for i in range(len(beta_exposure))]
        else:
            self.snp_names = snp_names
        
        # Validate
        assert len(self.beta_x) == len(self.beta_y) == len(self.se_x) == len(self.se_y), \
            "All input arrays must have same length"
        
        # Remove SNPs with zero exposure effect (non-informative)
        valid = (np.abs(self.beta_x) > 1e-10) & (self.se_x > 0) & (self.se_y > 0)
        self.beta_x = self.beta_x[valid]
        self.beta_y = self.beta_y[valid]
        self.se_x = self.se_x[valid]
        self.se_y = self.se_y[valid]
        self.snp_names = [name for name, v in zip(self.snp_names, valid) if v]
        
        print(f"\n📊 Loaded {len(self.beta_x)} SNPs for MR analysis")
    
    def ivw(self):
        """
        Inverse Variance Weighted (IVW) method.
        
        Returns
        -------
        results : dict
            IVW estimate, SE, p-value, heterogeneity stats
        """
        print("\n" + "="*70)
        print("INVERSE VARIANCE WEIGHTED (IVW)")
        print("="*70)
        
        # Weights (inverse variance)
        weights = (self.se_y**2 + (self.beta_y / self.beta_x)**2 * self.se_x**2)**-1
        
        # Weighted regression: β_y ~ β_x (no intercept)
        beta_ivw = np.sum(weights * self.beta_x * self.beta_y) / np.sum(weights * self.beta_x**2)
        
        # Standard error
        se_ivw = np.sqrt(1 / np.sum(weights * self.beta_x**2))
        
        # Z-score and p-value
        z_score = beta_ivw / se_ivw
        p_value = 2 * (1 - stats.norm.cdf(np.abs(z_score)))
        
        # 95% CI
        ci_lower = beta_ivw - 1.96 * se_ivw
        ci_upper = beta_ivw + 1.96 * se_ivw
        
        print(f"\n🎯 IVW Results:")
        print(f"  Causal Effect (β): {beta_ivw:.4f}")
        print(f"  Standard Error: {se_ivw:.4f}")
        print(f"  95% CI: [{ci_lower:.4f}, {ci_upper:.4f}]")
        print(f"  P-value: {p_value:.4e}")
        
        # Heterogeneity test (Cochran's Q).
        # The residuals are Wald ratios, so they must be weighted on that scale:
        # w_j = 1/SE(ratio_j)^2 = beta_x_j^2 / SE_y_j^2, which is the same
        # quantity the standard error above already uses. Weighting them with
        # 1/SE_y^2 instead mixes the outcome scale with the ratio scale and
        # inflates Q by roughly 1/beta_x^2, about 120-fold in this example,
        # which drove I-squared to 100% whatever the data did.
        wald_ratios = self.beta_y / self.beta_x
        residuals = wald_ratios - beta_ivw
        ratio_weights = weights * self.beta_x**2
        q_statistic = np.sum(ratio_weights * residuals**2)
        df = len(self.beta_x) - 1
        q_pvalue = 1 - stats.chi2.cdf(q_statistic, df)
        
        # I² statistic (percentage of variance due to heterogeneity)
        i_squared = max(0, (q_statistic - df) / q_statistic) * 100
        
        print(f"\n📈 Heterogeneity:")
        print(f"  Cochran's Q: {q_statistic:.2f} (df={df})")
        print(f"  Q p-value: {q_pvalue:.4e}")
        print(f"  I² statistic: {i_squared:.1f}%")
        
        if q_pvalue < 0.05:
            print(f"  ⚠️  Significant heterogeneity detected (Q p < 0.05)")
            print(f"  → May indicate pleiotropy or invalid instruments")
        else:
            print(f"  ✓ No significant heterogeneity (Q p ≥ 0.05)")
        
        print("\n" + "="*70)
        
        return {
            'method': 'IVW',
            'beta': beta_ivw,
            'se': se_ivw,
            'p_value': p_value,
            'ci_lower': ci_lower,
            'ci_upper': ci_upper,
            'q_statistic': q_statistic,
            'q_pvalue': q_pvalue,
            'i_squared': i_squared
        }
    
    def mr_egger(self):
        """
        MR-Egger regression.
        
        Allows for directional pleiotropy (non-zero intercept).
        
        Returns
        -------
        results : dict
            Slope (causal effect), intercept (pleiotropy), statistics
        """
        print("\n" + "="*70)
        print("MR-EGGER REGRESSION")
        print("="*70)
        
        # Weights
        weights = 1 / self.se_y**2
        
        # Weighted regression: β_y ~ β_x (WITH intercept)
        X = np.column_stack([np.ones(len(self.beta_x)), self.beta_x])
        W = np.diag(weights)
        
        # β = (X'WX)^-1 X'Wy
        beta = np.linalg.inv(X.T @ W @ X) @ X.T @ W @ self.beta_y
        
        intercept = beta[0]
        slope = beta[1]
        
        # Standard errors
        residuals = self.beta_y - (intercept + slope * self.beta_x)
        mse = np.sum(weights * residuals**2) / (len(self.beta_x) - 2)
        cov_matrix = mse * np.linalg.inv(X.T @ W @ X)
        
        se_intercept = np.sqrt(cov_matrix[0, 0])
        se_slope = np.sqrt(cov_matrix[1, 1])
        
        # P-values
        z_intercept = intercept / se_intercept
        p_intercept = 2 * (1 - stats.norm.cdf(np.abs(z_intercept)))
        
        z_slope = slope / se_slope
        p_slope = 2 * (1 - stats.norm.cdf(np.abs(z_slope)))
        
        # CIs
        ci_slope_lower = slope - 1.96 * se_slope
        ci_slope_upper = slope + 1.96 * se_slope
        
        print(f"\n🎯 MR-Egger Results:")
        print(f"  Intercept (α): {intercept:.4f} (SE={se_intercept:.4f}, p={p_intercept:.4e})")
        print(f"  Slope (β): {slope:.4f} (SE={se_slope:.4f}, p={p_slope:.4e})")
        print(f"  95% CI (slope): [{ci_slope_lower:.4f}, {ci_slope_upper:.4f}]")
        
        print(f"\n📊 Pleiotropy Assessment:")
        if p_intercept < 0.05:
            print(f"  ⚠️  Intercept ≠ 0 (p < 0.05): Directional pleiotropy detected")
            print(f"  → IVW estimate may be biased")
            print(f"  → MR-Egger slope preferred")
        else:
            print(f"  ✓ Intercept ≈ 0 (p ≥ 0.05): No evidence of pleiotropy")
            print(f"  → IVW and MR-Egger consistent")
        
        print("\n" + "="*70)
        
        return {
            'method': 'MR-Egger',
            'intercept': intercept,
            'se_intercept': se_intercept,
            'p_intercept': p_intercept,
            'beta': slope,
            'se': se_slope,
            'p_value': p_slope,
            'ci_lower': ci_slope_lower,
            'ci_upper': ci_slope_upper
        }
    
    def weighted_median(self):
        """
        Weighted median estimator.
        
        Robust to 50% invalid instruments.
        
        Returns
        -------
        results : dict
            Median causal effect and statistics
        """
        print("\n" + "="*70)
        print("WEIGHTED MEDIAN")
        print("="*70)
        
        # Wald ratios
        wald_ratios = self.beta_y / self.beta_x
        
        # Weights
        weights = 1 / (self.se_y / self.beta_x)**2
        weights = weights / np.sum(weights)  # Normalize
        
        # Weighted median
        sorted_idx = np.argsort(wald_ratios)
        sorted_ratios = wald_ratios[sorted_idx]
        sorted_weights = weights[sorted_idx]
        
        cumulative_weight = np.cumsum(sorted_weights)
        median_idx = np.searchsorted(cumulative_weight, 0.5)
        
        beta_wm = sorted_ratios[median_idx]
        
        # Bootstrap SE
        n_boot = 1000
        boot_estimates = []
        
        for _ in range(n_boot):
            # Resample with replacement
            boot_idx = np.random.choice(len(wald_ratios), size=len(wald_ratios), replace=True)
            boot_ratios = wald_ratios[boot_idx]
            boot_weights = weights[boot_idx]
            boot_weights = boot_weights / np.sum(boot_weights)
            
            # Weighted median
            boot_sorted_idx = np.argsort(boot_ratios)
            boot_sorted_ratios = boot_ratios[boot_sorted_idx]
            boot_sorted_weights = boot_weights[boot_sorted_idx]
            boot_cumulative = np.cumsum(boot_sorted_weights)
            boot_median_idx = np.searchsorted(boot_cumulative, 0.5)
            
            boot_estimates.append(boot_sorted_ratios[boot_median_idx])
        
        se_wm = np.std(boot_estimates)
        
        # P-value
        z_score = beta_wm / se_wm
        p_value = 2 * (1 - stats.norm.cdf(np.abs(z_score)))
        
        # CI
        ci_lower = beta_wm - 1.96 * se_wm
        ci_upper = beta_wm + 1.96 * se_wm
        
        print(f"\n🎯 Weighted Median Results:")
        print(f"  Causal Effect (β): {beta_wm:.4f}")
        print(f"  Standard Error: {se_wm:.4f}")
        print(f"  95% CI: [{ci_lower:.4f}, {ci_upper:.4f}]")
        print(f"  P-value: {p_value:.4e}")
        
        print(f"\n💡 Robustness:")
        print(f"  Valid if >50% of statistical weight from valid instruments")
        print(f"  Less influenced by outliers than IVW")
        
        print("\n" + "="*70)
        
        return {
            'method': 'Weighted Median',
            'beta': beta_wm,
            'se': se_wm,
            'p_value': p_value,
            'ci_lower': ci_lower,
            'ci_upper': ci_upper
        }
    
    def leave_one_out(self):
        """
        Leave-one-out sensitivity analysis.
        
        Check if individual SNPs drive results.
        
        Returns
        -------
        loo_results : DataFrame
            IVW estimates excluding each SNP
        """
        print("\n" + "="*70)
        print("LEAVE-ONE-OUT ANALYSIS")
        print("="*70)
        
        loo_results = []
        
        for i in range(len(self.beta_x)):
            # Exclude SNP i
            mask = np.ones(len(self.beta_x), dtype=bool)
            mask[i] = False
            
            beta_x_loo = self.beta_x[mask]
            beta_y_loo = self.beta_y[mask]
            se_x_loo = self.se_x[mask]
            se_y_loo = self.se_y[mask]
            
            # IVW
            weights = (se_y_loo**2 + (beta_y_loo / beta_x_loo)**2 * se_x_loo**2)**-1
            beta_ivw = np.sum(weights * beta_x_loo * beta_y_loo) / np.sum(weights * beta_x_loo**2)
            se_ivw = np.sqrt(1 / np.sum(weights * beta_x_loo**2))
            
            ci_lower = beta_ivw - 1.96 * se_ivw
            ci_upper = beta_ivw + 1.96 * se_ivw
            
            loo_results.append({
                'Excluded_SNP': self.snp_names[i],
                'Beta': beta_ivw,
                'SE': se_ivw,
                'CI_Lower': ci_lower,
                'CI_Upper': ci_upper
            })
        
        loo_df = pd.DataFrame(loo_results)
        
        # Summary
        beta_range = loo_df['Beta'].max() - loo_df['Beta'].min()
        mean_beta = loo_df['Beta'].mean()
        
        print(f"\n📊 Leave-One-Out Summary:")
        print(f"  Number of SNPs: {len(loo_df)}")
        print(f"  Mean β (excluding each): {mean_beta:.4f}")
        print(f"  Range: {beta_range:.4f}")
        print(f"  Min β: {loo_df['Beta'].min():.4f} (excluding {loo_df.loc[loo_df['Beta'].idxmin(), 'Excluded_SNP']})")
        print(f"  Max β: {loo_df['Beta'].max():.4f} (excluding {loo_df.loc[loo_df['Beta'].idxmax(), 'Excluded_SNP']})")
        
        if beta_range / np.abs(mean_beta) > 0.5:
            print(f"\n  ⚠️  Large variability: Results sensitive to individual SNPs")
        else:
            print(f"\n  ✓ Stable estimates: Results robust to individual SNPs")
        
        print("\n" + "="*70)
        
        return loo_df

def visualize_mr_results(mr, results_ivw, results_egger, results_wm):
    """
    Visualize MR results with scatter plot and forest plot.
    
    Parameters
    ----------
    mr : MendelianRandomization object
    results_ivw, results_egger, results_wm : dict
        Results from each method
    """
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    
    # Scatter plot
    ax = axes[0]
    
    # Wald ratios
    wald_ratios = mr.beta_y / mr.beta_x
    
    # Plot SNPs
    ax.scatter(mr.beta_x, mr.beta_y, s=100, alpha=0.6, 
              edgecolors='black', linewidths=2, c='steelblue', label='SNPs')
    
    # IVW line
    x_range = np.array([mr.beta_x.min(), mr.beta_x.max()])
    y_ivw = results_ivw['beta'] * x_range
    ax.plot(x_range, y_ivw, 'r-', linewidth=3, label=f"IVW (β={results_ivw['beta']:.3f})")
    
    # MR-Egger line
    y_egger = results_egger['intercept'] + results_egger['beta'] * x_range
    ax.plot(x_range, y_egger, 'g--', linewidth=3, label=f"MR-Egger (β={results_egger['beta']:.3f})")
    
    # Weighted median (horizontal line at median Wald ratio)
    ax.axhline(results_wm['beta'] * np.median(mr.beta_x), color='purple', 
              linestyle=':', linewidth=3, label=f"Weighted Median (β={results_wm['beta']:.3f})")
    
    ax.set_xlabel('SNP Effect on Exposure (β_X)', fontweight='bold', fontsize=12)
    ax.set_ylabel('SNP Effect on Outcome (β_Y)', fontweight='bold', fontsize=12)
    ax.set_title('MR Scatter Plot', fontweight='bold', fontsize=14)
    ax.legend()
    ax.grid(alpha=0.3)
    
    # Add SNP labels for outliers
    wald_mean = np.mean(wald_ratios)
    wald_std = np.std(wald_ratios)
    outliers = np.abs(wald_ratios - wald_mean) > 2 * wald_std
    
    for i, is_outlier in enumerate(outliers):
        if is_outlier:
            ax.annotate(mr.snp_names[i], 
                       xy=(mr.beta_x[i], mr.beta_y[i]),
                       xytext=(5, 5), textcoords='offset points',
                       fontsize=9, fontweight='bold',
                       bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.7))
    
    # Forest plot
    ax = axes[1]
    
    methods = [results_ivw, results_egger, results_wm]
    method_names = ['IVW', 'MR-Egger', 'Weighted Median']
    colors = ['red', 'green', 'purple']
    
    y_pos = np.arange(len(methods))
    
    for i, (result, name, color) in enumerate(zip(methods, method_names, colors)):
        beta = result['beta']
        ci_lower = result['ci_lower']
        ci_upper = result['ci_upper']
        
        # Point estimate
        ax.scatter([beta], [i], s=200, c=color, marker='D', edgecolors='black', linewidths=2, zorder=3)
        
        # CI
        ax.plot([ci_lower, ci_upper], [i, i], color=color, linewidth=4, alpha=0.6)
        
        # Label
        ax.text(beta, i + 0.15, f"{beta:.3f} [{ci_lower:.3f}, {ci_upper:.3f}]",
               ha='center', va='bottom', fontsize=10, fontweight='bold')
    
    # Null line
    ax.axvline(0, color='black', linestyle='--', linewidth=2, label='Null')
    
    ax.set_yticks(y_pos)
    ax.set_yticklabels(method_names)
    ax.set_xlabel('Causal Effect (β)', fontweight='bold', fontsize=12)
    ax.set_title('MR Forest Plot', fontweight='bold', fontsize=14)
    ax.legend()
    ax.grid(axis='x', alpha=0.3)
    
    plt.tight_layout()
    plt.show()

# Example: Two-sample MR analysis
print("\n=== Example: Mendelian Randomization Analysis ===")

np.random.seed(42)

# Simulate instruments (10 SNPs)
n_snps = 10

# True causal effect: β_causal = -0.3
beta_causal = -0.3

# SNP effects on exposure (protein level)
beta_exposure = np.random.uniform(0.05, 0.15, n_snps)
se_exposure = np.random.uniform(0.01, 0.02, n_snps)

# SNP effects on outcome (disease) = causal effect + noise
beta_outcome = beta_causal * beta_exposure + np.random.normal(0, 0.01, n_snps)
se_outcome = np.random.uniform(0.02, 0.04, n_snps)

# Add one pleiotropic SNP (violates exclusion restriction)
beta_outcome[0] += 0.05  # Direct effect on outcome

# SNP names
snp_names = [f'rs{i:07d}' for i in range(1, n_snps + 1)]

print(f"\n📊 Simulated Data:")
print(f"  Number of SNPs: {n_snps}")
print(f"  True causal effect: {beta_causal:.3f}")
print(f"  Pleiotropic SNP: {snp_names[0]} (violates exclusion)")

# Initialize MR
mr = MendelianRandomization(beta_exposure, beta_outcome, se_exposure, se_outcome, snp_names)

# Run analyses
results_ivw = mr.ivw()
results_egger = mr.mr_egger()
results_wm = mr.weighted_median()

# Leave-one-out
loo_results = mr.leave_one_out()

# Visualize
visualize_mr_results(mr, results_ivw, results_egger, results_wm)
