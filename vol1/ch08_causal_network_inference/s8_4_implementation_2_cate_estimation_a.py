# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.4 Counterfactual Reasoning and Personalized Predictions > 8.4.3 Python Implementation: ITE and CATE Estimation > Implementation 2: CATE Estimation and Treatment Recommendations
# Source file: section_8_4_counterfactual_reasoning.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from sklearn.ensemble import GradientBoostingRegressor

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def estimate_cate(X, T, Y, model_class=GradientBoostingRegressor, 
                  n_bins=5, feature_names=None):
    """
    Estimate Conditional Average Treatment Effects (CATEs).
    
    Parameters
    ----------
    X : array-like
        Covariates
    T : array-like
        Treatment
    Y : array-like
        Outcome
    model_class : class
        Model class
    n_bins : int
        Number of bins for discretizing continuous covariates
    feature_names : list
        Names of features
    
    Returns
    -------
    cate_results : DataFrame
        CATE estimates for each subgroup
    """
    print("\n" + "="*70)
    print("CONDITIONAL AVERAGE TREATMENT EFFECT (CATE) ESTIMATION")
    print("="*70)
    
    # Estimate ITEs using T-Learner
    meta = MetaLearners(model_class=model_class, n_estimators=100, max_depth=3)
    _, _, ite = meta.t_learner(X, T, Y)
    
    # Analyze CATE by discretizing features
    if feature_names is None:
        feature_names = [f'X{i}' for i in range(X.shape[1])]
    
    cate_results = []
    
    for feat_idx, feat_name in enumerate(feature_names):
        # Discretize feature into bins
        feature_values = X[:, feat_idx]
        bins = np.percentile(feature_values, np.linspace(0, 100, n_bins + 1))
        bin_labels = [f'Q{i+1}' for i in range(n_bins)]
        
        # Assign to bins
        binned = np.digitize(feature_values, bins[1:-1])
        
        # Calculate CATE per bin
        for bin_idx in range(n_bins):
            mask = binned == bin_idx
            
            if mask.sum() > 0:
                cate = np.mean(ite[mask])
                cate_std = np.std(ite[mask])
                n_samples = mask.sum()
                
                # Confidence interval
                se = cate_std / np.sqrt(n_samples)
                ci_lower = cate - 1.96 * se
                ci_upper = cate + 1.96 * se
                
                cate_results.append({
                    'Feature': feat_name,
                    'Bin': bin_labels[bin_idx],
                    'Range': f'[{bins[bin_idx]:.2f}, {bins[bin_idx+1]:.2f}]',
                    'CATE': cate,
                    'Std': cate_std,
                    'N': n_samples,
                    'CI_Lower': ci_lower,
                    'CI_Upper': ci_upper
                })
    
    cate_df = pd.DataFrame(cate_results)
    
    print(f"\n📊 CATE Analysis:")
    print(f"  Features analyzed: {len(feature_names)}")
    print(f"  Bins per feature: {n_bins}")
    print(f"  Total subgroups: {len(cate_df)}")
    
    # Identify high/low benefit subgroups
    high_benefit = cate_df.nlargest(5, 'CATE')
    low_benefit = cate_df.nsmallest(5, 'CATE')
    
    print(f"\n🎯 Top 5 High-Benefit Subgroups:")
    print(high_benefit[['Feature', 'Bin', 'CATE', 'N']].to_string(index=False))
    
    print(f"\n⚠️  Top 5 Low-Benefit Subgroups:")
    print(low_benefit[['Feature', 'Bin', 'CATE', 'N']].to_string(index=False))
    
    print("\n" + "="*70)
    
    return cate_df

def visualize_cate(cate_df, feature_name=None):
    """
    Visualize CATE across subgroups.
    
    Parameters
    ----------
    cate_df : DataFrame
        CATE results from estimate_cate
    feature_name : str, optional
        Specific feature to visualize (default: all features)
    """
    if feature_name:
        data = cate_df[cate_df['Feature'] == feature_name]
        n_features = 1
    else:
        data = cate_df
        n_features = data['Feature'].nunique()
    
    fig, axes = plt.subplots(n_features, 1, figsize=(12, 4*n_features))
    
    if n_features == 1:
        axes = [axes]
    
    for idx, feat in enumerate(data['Feature'].unique()):
        ax = axes[idx]
        
        feat_data = data[data['Feature'] == feat].sort_values('Bin')
        
        x_pos = np.arange(len(feat_data))
        
        # Bar plot with error bars
        ax.bar(x_pos, feat_data['CATE'], yerr=feat_data['Std'], 
              capsize=5, alpha=0.7, color='steelblue', edgecolor='black')
        
        # Zero line
        ax.axhline(0, color='red', linestyle='--', linewidth=2)
        
        # Labels
        ax.set_xticks(x_pos)
        ax.set_xticklabels([f"{row['Bin']}\n{row['Range']}" 
                            for _, row in feat_data.iterrows()],
                          rotation=0, ha='center')
        
        ax.set_xlabel('Subgroup (Bin)', fontweight='bold', fontsize=12)
        ax.set_ylabel('CATE', fontweight='bold', fontsize=12)
        ax.set_title(f'Conditional Average Treatment Effect: {feat}', 
                    fontweight='bold', fontsize=14)
        ax.grid(axis='y', alpha=0.3)
        
        # Annotate values
        for i, (_, row) in enumerate(feat_data.iterrows()):
            ax.text(i, row['CATE'] + row['Std'] + 0.1, 
                   f"{row['CATE']:.2f}\n(n={int(row['N'])})",
                   ha='center', va='bottom', fontsize=9)
    
    plt.tight_layout()
    plt.show()

def treatment_recommendation(X, ite, feature_names=None, top_n=10):
    """
    Recommend treatment for individuals based on estimated ITE.
    
    Parameters
    ----------
    X : array-like
        Covariates
    ite : array-like
        Estimated ITEs
    feature_names : list
        Feature names
    top_n : int
        Number of top/bottom individuals to show
    
    Returns
    -------
    recommendations : DataFrame
        Treatment recommendations
    """
    print("\n" + "="*70)
    print("PERSONALIZED TREATMENT RECOMMENDATIONS")
    print("="*70)
    
    if feature_names is None:
        feature_names = [f'X{i}' for i in range(X.shape[1])]
    
    # Create DataFrame
    data = pd.DataFrame(X, columns=feature_names)
    data['ITE'] = ite
    data['Recommendation'] = np.where(ite > 0, 'Treat', 'Control')
    data['Benefit'] = np.abs(ite)
    
    # Statistics
    n_treat = (data['Recommendation'] == 'Treat').sum()
    n_control = (data['Recommendation'] == 'Control').sum()
    
    print(f"\n📊 Overall Recommendations:")
    print(f"  Recommend Treatment: {n_treat} ({100*n_treat/len(data):.1f}%)")
    print(f"  Recommend Control: {n_control} ({100*n_control/len(data):.1f}%)")
    
    # Top benefit from treatment
    top_treatment = data[data['ITE'] > 0].nlargest(top_n, 'ITE')
    
    print(f"\n🎯 Top {top_n} Individuals Most Likely to Benefit from Treatment:")
    print(top_treatment[feature_names + ['ITE']].to_string(index=False))
    
    # Top benefit from control
    top_control = data[data['ITE'] < 0].nsmallest(top_n, 'ITE')
    
    print(f"\n⚠️  Top {top_n} Individuals Who Should Avoid Treatment:")
    print(top_control[feature_names + ['ITE']].to_string(index=False))
    
    print("\n" + "="*70)
    
    return data

# Continue example: CATE and recommendations
print("\n\n=== Example: CATE Estimation and Treatment Recommendations ===")

# Estimate CATE
feature_names = [f'Feature_{i}' for i in range(n_features)]
cate_results = estimate_cate(X, T, Y, feature_names=feature_names)

# Visualize CATE for first feature
visualize_cate(cate_results, feature_name='Feature_0')

# Treatment recommendations
recommendations = treatment_recommendation(X, ite_t, feature_names=feature_names)
