# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.4 Counterfactual Reasoning and Personalized Predictions > 8.4.5 Python Implementation: Uplift Modeling
# Source file: section_8_4_counterfactual_reasoning.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from sklearn.ensemble import GradientBoostingRegressor
from sklearn.metrics import mean_squared_error

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from sklearn.model_selection import StratifiedKFold

class UpliftModel:
    """
    Uplift modeling for treatment effect estimation.
    
    Identifies individuals most likely to respond to treatment.
    """
    
    def __init__(self, model_class=GradientBoostingRegressor, **model_params):
        self.model_class = model_class
        self.model_params = model_params
        
    def fit_predict(self, X, T, Y):
        """
        Fit uplift model and predict treatment effects.
        
        Uses T-Learner approach.
        
        Parameters
        ----------
        X : array-like
            Covariates
        T : array-like
            Treatment
        Y : array-like
            Outcome
        
        Returns
        -------
        uplift_scores : array-like
            Uplift scores for each individual
        """
        print("\n" + "="*70)
        print("UPLIFT MODELING")
        print("="*70)
        
        # Split by treatment
        treated_mask = T == 1
        control_mask = T == 0
        
        # Train models
        model_treated = self.model_class(**self.model_params)
        model_control = self.model_class(**self.model_params)
        
        model_treated.fit(X[treated_mask], Y[treated_mask])
        model_control.fit(X[control_mask], Y[control_mask])
        
        # Predict probabilities for all
        p_treated = model_treated.predict(X)
        p_control = model_control.predict(X)
        
        # Uplift score
        uplift = p_treated - p_control
        
        print(f"\n📊 Uplift Statistics:")
        print(f"  Mean Uplift: {np.mean(uplift):.3f}")
        print(f"  Std Dev: {np.std(uplift):.3f}")
        print(f"  Range: [{np.min(uplift):.3f}, {np.max(uplift):.3f}]")
        
        # Classify patients
        persuadables = (uplift > 0.5).sum()
        do_not_disturb = (uplift < -0.5).sum()
        neutral = len(uplift) - persuadables - do_not_disturb
        
        print(f"\n🎯 Patient Classification:")
        print(f"  Persuadables (ITE > 0.5): {persuadables} ({100*persuadables/len(uplift):.1f}%)")
        print(f"  Do-Not-Disturbs (ITE < -0.5): {do_not_disturb} ({100*do_not_disturb/len(uplift):.1f}%)")
        print(f"  Neutral (-0.5 < ITE < 0.5): {neutral} ({100*neutral/len(uplift):.1f}%)")
        
        print("\n" + "="*70)
        
        return uplift
    
    def evaluate_uplift(self, X, T, Y, uplift_scores, n_quantiles=10):
        """
        Evaluate uplift model using uplift curve.
        
        Parameters
        ----------
        X, T, Y : array-like
            Data
        uplift_scores : array-like
            Predicted uplift scores
        n_quantiles : int
            Number of quantiles for curve
        
        Returns
        -------
        uplift_curve : DataFrame
            Uplift curve data
        """
        # Sort by uplift score (descending)
        sorted_idx = np.argsort(-uplift_scores)
        
        X_sorted = X[sorted_idx]
        T_sorted = T[sorted_idx]
        Y_sorted = Y[sorted_idx]
        
        # Calculate cumulative gains
        quantile_size = len(X) // n_quantiles
        
        results = []
        
        for q in range(1, n_quantiles + 1):
            # Top q quantiles
            mask = np.arange(len(X)) < (q * quantile_size)
            
            X_q = X_sorted[mask]
            T_q = T_sorted[mask]
            Y_q = Y_sorted[mask]
            
            # Treatment effect in this quantile
            treated_mask = T_q == 1
            control_mask = T_q == 0
            
            if treated_mask.sum() > 0 and control_mask.sum() > 0:
                ate_q = Y_q[treated_mask].mean() - Y_q[control_mask].mean()
            else:
                ate_q = 0
            
            results.append({
                'Quantile': q,
                'Percentage': q * 100 / n_quantiles,
                'ATE': ate_q,
                'N': len(X_q)
            })
        
        return pd.DataFrame(results)

def visualize_uplift(uplift_scores, uplift_curve, true_ite=None):
    """
    Visualize uplift analysis.
    
    Parameters
    ----------
    uplift_scores : array-like
        Predicted uplift scores
    uplift_curve : DataFrame
        Uplift curve from evaluate_uplift
    true_ite : array-like, optional
        True ITEs
    """
    fig, axes = plt.subplots(2, 2, figsize=(15, 12))
    
    # Uplift score distribution
    ax = axes[0, 0]
    ax.hist(uplift_scores, bins=50, alpha=0.7, color='steelblue', edgecolor='black')
    ax.axvline(0, color='red', linestyle='--', linewidth=2, label='Zero uplift')
    ax.axvline(0.5, color='green', linestyle='--', linewidth=1.5, label='Persuadable threshold')
    ax.axvline(-0.5, color='orange', linestyle='--', linewidth=1.5, label='Do-not-disturb threshold')
    ax.set_xlabel('Uplift Score', fontweight='bold', fontsize=12)
    ax.set_ylabel('Frequency', fontweight='bold', fontsize=12)
    ax.set_title('Distribution of Uplift Scores', fontweight='bold', fontsize=14)
    ax.legend()
    ax.grid(alpha=0.3)
    
    # Uplift curve
    ax = axes[0, 1]
    ax.plot(uplift_curve['Percentage'], uplift_curve['ATE'], 
           marker='o', linewidth=3, markersize=8, color='purple', label='Uplift Curve')
    ax.axhline(0, color='red', linestyle='--', linewidth=2)
    ax.fill_between(uplift_curve['Percentage'], 0, uplift_curve['ATE'], 
                    alpha=0.3, color='purple')
    ax.set_xlabel('Percentage Targeted (%)', fontweight='bold', fontsize=12)
    ax.set_ylabel('Average Treatment Effect', fontweight='bold', fontsize=12)
    ax.set_title('Uplift Curve (Treatment Prioritization)', fontweight='bold', fontsize=14)
    ax.legend()
    ax.grid(alpha=0.3)
    
    # Patient classification
    ax = axes[1, 0]
    persuadables = (uplift_scores > 0.5).sum()
    do_not_disturb = (uplift_scores < -0.5).sum()
    neutral = len(uplift_scores) - persuadables - do_not_disturb
    
    categories = ['Persuadables\n(Treat)', 'Neutral', 'Do-Not-Disturb\n(Avoid)']
    counts = [persuadables, neutral, do_not_disturb]
    colors = ['green', 'gray', 'red']
    
    bars = ax.bar(categories, counts, color=colors, alpha=0.7, edgecolor='black', linewidth=2)
    
    # Add percentages
    for bar, count in zip(bars, counts):
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
               f'{count}\n({100*count/len(uplift_scores):.1f}%)',
               ha='center', va='bottom', fontweight='bold', fontsize=11)
    
    ax.set_ylabel('Number of Patients', fontweight='bold', fontsize=12)
    ax.set_title('Patient Classification by Uplift', fontweight='bold', fontsize=14)
    ax.grid(axis='y', alpha=0.3)
    
    # True vs Predicted (if available)
    if true_ite is not None:
        ax = axes[1, 1]
        ax.scatter(true_ite, uplift_scores, alpha=0.5, s=30, color='purple')
        
        # Perfect prediction line
        min_val = min(true_ite.min(), uplift_scores.min())
        max_val = max(true_ite.max(), uplift_scores.max())
        ax.plot([min_val, max_val], [min_val, max_val], 'k--', linewidth=2, label='Perfect')
        
        # Correlation
        corr = np.corrcoef(true_ite, uplift_scores)[0, 1]
        rmse = np.sqrt(mean_squared_error(true_ite, uplift_scores))
        
        ax.set_xlabel('True ITE', fontweight='bold', fontsize=12)
        ax.set_ylabel('Predicted Uplift', fontweight='bold', fontsize=12)
        ax.set_title(f'True vs Predicted (Corr={corr:.3f}, RMSE={rmse:.3f})', 
                    fontweight='bold', fontsize=14)
        ax.legend()
        ax.grid(alpha=0.3)
    else:
        axes[1, 1].axis('off')
    
    plt.tight_layout()
    plt.show()

# Example: Uplift modeling
print("\n\n=== Example: Uplift Modeling for Treatment Prioritization ===")

# Initialize uplift model
uplift_model = UpliftModel(
    model_class=GradientBoostingRegressor,
    n_estimators=100,
    max_depth=3,
    random_state=42
)

# Fit and predict
uplift_scores = uplift_model.fit_predict(X, T, Y)

# Evaluate
uplift_curve = uplift_model.evaluate_uplift(X, T, Y, uplift_scores)

print(f"\n📈 Uplift Curve:")
print(uplift_curve.to_string(index=False))

# Visualize
visualize_uplift(uplift_scores, uplift_curve, true_ite=true_ite)
