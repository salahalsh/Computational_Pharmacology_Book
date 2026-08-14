# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.4 Counterfactual Reasoning and Personalized Predictions > 8.4.3 Python Implementation: ITE and CATE Estimation > Implementation 1: S-Learner and T-Learner
# Source file: section_8_4_counterfactual_reasoning.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import train_test_split
from sklearn.metrics import mean_squared_error, r2_score
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

class MetaLearners:
    """
    Meta-learners for estimating Individual Treatment Effects (ITEs).
    
    Implements:
    - S-Learner: Single model
    - T-Learner: Two models (treated and control)
    """
    
    def __init__(self, model_class=RandomForestRegressor, **model_params):
        """
        Parameters
        ----------
        model_class : class
            Base model class (e.g., RandomForestRegressor)
        **model_params : dict
            Parameters for the base model
        """
        self.model_class = model_class
        self.model_params = model_params
        
    def s_learner(self, X, T, Y):
        """
        S-Learner: Single model approach.
        
        Train one model on [X, T] to predict Y.
        
        Parameters
        ----------
        X : array-like
            Covariates (n_samples, n_features)
        T : array-like
            Treatment indicator (n_samples,)
        Y : array-like
            Outcome (n_samples,)
        
        Returns
        -------
        model : fitted model
        ite : array-like
            Individual treatment effects
        """
        print("\n" + "="*70)
        print("S-LEARNER (Single Model Approach)")
        print("="*70)
        
        # Combine X and T
        X_combined = np.column_stack([X, T])
        
        # Train model
        model = self.model_class(**self.model_params)
        model.fit(X_combined, Y)
        
        # Predict counterfactuals
        X_treated = np.column_stack([X, np.ones(len(X))])
        X_control = np.column_stack([X, np.zeros(len(X))])
        
        Y1_pred = model.predict(X_treated)
        Y0_pred = model.predict(X_control)
        
        # ITE
        ite = Y1_pred - Y0_pred
        
        # Statistics
        ate = np.mean(ite)
        ate_std = np.std(ite)
        
        print(f"\n📊 S-Learner Results:")
        print(f"  ATE (Average Treatment Effect): {ate:.3f}")
        print(f"  ITE Std Dev: {ate_std:.3f}")
        print(f"  ITE Range: [{np.min(ite):.3f}, {np.max(ite):.3f}]")
        
        # Training performance
        Y_pred = model.predict(X_combined)
        train_r2 = r2_score(Y, Y_pred)
        train_rmse = np.sqrt(mean_squared_error(Y, Y_pred))
        
        print(f"\n📈 Training Performance:")
        print(f"  R²: {train_r2:.3f}")
        print(f"  RMSE: {train_rmse:.3f}")
        
        print("\n" + "="*70)
        
        return model, ite
    
    def t_learner(self, X, T, Y):
        """
        T-Learner: Two model approach.
        
        Train separate models for treated and control groups.
        
        Parameters
        ----------
        X : array-like
            Covariates (n_samples, n_features)
        T : array-like
            Treatment indicator (n_samples,)
        Y : array-like
            Outcome (n_samples,)
        
        Returns
        -------
        model_1 : fitted model for treated
        model_0 : fitted model for control
        ite : array-like
            Individual treatment effects
        """
        print("\n" + "="*70)
        print("T-LEARNER (Two Model Approach)")
        print("="*70)
        
        # Split data
        treated_mask = T == 1
        control_mask = T == 0
        
        X_treated = X[treated_mask]
        Y_treated = Y[treated_mask]
        
        X_control = X[control_mask]
        Y_control = Y[control_mask]
        
        print(f"\n📊 Data Split:")
        print(f"  Treated: {len(X_treated)} samples")
        print(f"  Control: {len(X_control)} samples")
        
        # Train separate models
        model_1 = self.model_class(**self.model_params)
        model_0 = self.model_class(**self.model_params)
        
        model_1.fit(X_treated, Y_treated)
        model_0.fit(X_control, Y_control)
        
        # Predict counterfactuals for all individuals
        Y1_pred = model_1.predict(X)
        Y0_pred = model_0.predict(X)
        
        # ITE
        ite = Y1_pred - Y0_pred
        
        # Statistics
        ate = np.mean(ite)
        ate_std = np.std(ite)
        
        print(f"\n📊 T-Learner Results:")
        print(f"  ATE (Average Treatment Effect): {ate:.3f}")
        print(f"  ITE Std Dev: {ate_std:.3f}")
        print(f"  ITE Range: [{np.min(ite):.3f}, {np.max(ite):.3f}]")
        
        # Training performance
        Y1_pred_treated = model_1.predict(X_treated)
        Y0_pred_control = model_0.predict(X_control)
        
        r2_treated = r2_score(Y_treated, Y1_pred_treated)
        r2_control = r2_score(Y_control, Y0_pred_control)
        
        rmse_treated = np.sqrt(mean_squared_error(Y_treated, Y1_pred_treated))
        rmse_control = np.sqrt(mean_squared_error(Y_control, Y0_pred_control))
        
        print(f"\n📈 Training Performance:")
        print(f"  Treated - R²: {r2_treated:.3f}, RMSE: {rmse_treated:.3f}")
        print(f"  Control - R²: {r2_control:.3f}, RMSE: {rmse_control:.3f}")
        
        print("\n" + "="*70)
        
        return model_1, model_0, ite

def visualize_ite_distribution(ite_s, ite_t, true_ite=None, method_names=['S-Learner', 'T-Learner']):
    """
    Visualize ITE distributions and compare methods.
    
    Parameters
    ----------
    ite_s : array-like
        ITEs from S-Learner
    ite_t : array-like
        ITEs from T-Learner
    true_ite : array-like, optional
        True ITEs (if available from simulation)
    method_names : list
        Names of methods
    """
    fig, axes = plt.subplots(2, 2, figsize=(15, 12))
    
    # ITE distributions
    ax = axes[0, 0]
    ax.hist(ite_s, bins=30, alpha=0.6, label=method_names[0], color='blue', edgecolor='black')
    ax.hist(ite_t, bins=30, alpha=0.6, label=method_names[1], color='red', edgecolor='black')
    if true_ite is not None:
        ax.axvline(np.mean(true_ite), color='green', linestyle='--', linewidth=2, label='True ATE')
    ax.axvline(np.mean(ite_s), color='blue', linestyle='--', linewidth=2, alpha=0.7)
    ax.axvline(np.mean(ite_t), color='red', linestyle='--', linewidth=2, alpha=0.7)
    ax.set_xlabel('Individual Treatment Effect', fontweight='bold', fontsize=12)
    ax.set_ylabel('Frequency', fontweight='bold', fontsize=12)
    ax.set_title('ITE Distribution Comparison', fontweight='bold', fontsize=14)
    ax.legend()
    ax.grid(alpha=0.3)
    
    # True vs Estimated (if true ITE available)
    if true_ite is not None:
        ax = axes[0, 1]
        ax.scatter(true_ite, ite_s, alpha=0.5, s=30, label=method_names[0], color='blue')
        ax.scatter(true_ite, ite_t, alpha=0.5, s=30, label=method_names[1], color='red')
        
        # Perfect prediction line
        min_val = min(true_ite.min(), ite_s.min(), ite_t.min())
        max_val = max(true_ite.max(), ite_s.max(), ite_t.max())
        ax.plot([min_val, max_val], [min_val, max_val], 'k--', linewidth=2, label='Perfect')
        
        ax.set_xlabel('True ITE', fontweight='bold', fontsize=12)
        ax.set_ylabel('Estimated ITE', fontweight='bold', fontsize=12)
        ax.set_title('True vs Estimated ITE', fontweight='bold', fontsize=14)
        ax.legend()
        ax.grid(alpha=0.3)
        
        # Calculate errors
        rmse_s = np.sqrt(mean_squared_error(true_ite, ite_s))
        rmse_t = np.sqrt(mean_squared_error(true_ite, ite_t))
        
        ax.text(0.05, 0.95, f'RMSE:\n{method_names[0]}: {rmse_s:.3f}\n{method_names[1]}: {rmse_t:.3f}',
               transform=ax.transAxes, fontsize=11, verticalalignment='top',
               bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    # ITE rank comparison
    ax = axes[1, 0]
    rank_s = stats.rankdata(ite_s)
    rank_t = stats.rankdata(ite_t)
    ax.scatter(rank_s, rank_t, alpha=0.5, s=30, color='purple')
    
    # Correlation
    corr = np.corrcoef(rank_s, rank_t)[0, 1]
    
    min_rank = min(rank_s.min(), rank_t.min())
    max_rank = max(rank_s.max(), rank_t.max())
    ax.plot([min_rank, max_rank], [min_rank, max_rank], 'k--', linewidth=2)
    
    ax.set_xlabel(f'{method_names[0]} Rank', fontweight='bold', fontsize=12)
    ax.set_ylabel(f'{method_names[1]} Rank', fontweight='bold', fontsize=12)
    ax.set_title(f'ITE Ranking Comparison (Corr={corr:.3f})', fontweight='bold', fontsize=14)
    ax.grid(alpha=0.3)
    
    # Summary statistics
    ax = axes[1, 1]
    ax.axis('off')
    
    stats_text = f"""
    Summary Statistics:
    
    {method_names[0]}:
      Mean ITE: {np.mean(ite_s):.3f}
      Std Dev: {np.std(ite_s):.3f}
      Range: [{np.min(ite_s):.3f}, {np.max(ite_s):.3f}]
    
    {method_names[1]}:
      Mean ITE: {np.mean(ite_t):.3f}
      Std Dev: {np.std(ite_t):.3f}
      Range: [{np.min(ite_t):.3f}, {np.max(ite_t):.3f}]
    
    Agreement:
      Rank Correlation: {corr:.3f}
    """
    
    if true_ite is not None:
        stats_text += f"""
    True ITEs:
      Mean ITE: {np.mean(true_ite):.3f}
      Std Dev: {np.std(true_ite):.3f}
      
    Errors (RMSE):
      {method_names[0]}: {np.sqrt(mean_squared_error(true_ite, ite_s)):.3f}
      {method_names[1]}: {np.sqrt(mean_squared_error(true_ite, ite_t)):.3f}
    """
    
    ax.text(0.1, 0.9, stats_text, transform=ax.transAxes, 
           fontsize=11, verticalalignment='top', fontfamily='monospace',
           bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.5))
    
    plt.tight_layout()
    plt.show()

# Example: Simulate heterogeneous treatment effects
print("\n=== Example: Estimating Individual Treatment Effects ===")

np.random.seed(42)

# Simulate data with heterogeneous treatment effects
n_samples = 1000
n_features = 5

# Covariates
X = np.random.randn(n_samples, n_features)

# Treatment assignment (randomized, 50-50)
T = np.random.binomial(1, 0.5, n_samples)

# True ITE depends on covariates (heterogeneous)
# ITE = 2*X₁ + X₂ - 0.5*X₁*X₂
true_ite = 2*X[:, 0] + X[:, 1] - 0.5*X[:, 0]*X[:, 1]

# Outcome model
# Y(0) = X₀ + X₁ + ε
# Y(1) = Y(0) + ITE
Y0 = X[:, 0] + X[:, 1] + np.random.randn(n_samples) * 0.5
Y1 = Y0 + true_ite

# Observed outcome (depends on treatment)
Y = T * Y1 + (1 - T) * Y0

print(f"\n📊 Simulated Data:")
print(f"  Samples: {n_samples}")
print(f"  Features: {n_features}")
print(f"  Treated: {T.sum()} ({100*T.mean():.1f}%)")
print(f"  Control: {len(T)-T.sum()} ({100*(1-T.mean()):.1f}%)")
print(f"  True ATE: {np.mean(true_ite):.3f}")
print(f"  True ITE Std Dev: {np.std(true_ite):.3f}")

# Initialize meta-learners
meta = MetaLearners(
    model_class=GradientBoostingRegressor,
    n_estimators=100,
    max_depth=3,
    random_state=42
)

# S-Learner
model_s, ite_s = meta.s_learner(X, T, Y)

# T-Learner
model_1, model_0, ite_t = meta.t_learner(X, T, Y)

# Visualize
visualize_ite_distribution(ite_s, ite_t, true_ite=true_ite)
