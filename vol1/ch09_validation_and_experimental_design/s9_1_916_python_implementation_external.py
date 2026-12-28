# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.1 In Silico Validation Strategies > 9.1.6 Python Implementation: External Validation
# Source file: section_9_1_in_silico_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from sklearn.ensemble import RandomForestClassifier

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from sklearn.metrics import (
    roc_curve, roc_auc_score, precision_recall_curve, 
    average_precision_score, calibration_curve
)
from sklearn.calibration import CalibratedClassifierCV

class ExternalValidator:
    """
    External validation for network pharmacology models.
    
    Evaluates generalization to independent datasets.
    """
    
    def __init__(self):
        pass
    
    def validate_external_cohort(self, model, X_train, y_train, 
                                 X_external, y_external, 
                                 cohort_name="External"):
        """
        Comprehensive external validation.
        
        Parameters
        ----------
        model : estimator
            Trained model
        X_train, y_train : arrays
            Training data (for comparison)
        X_external, y_external : arrays
            External validation data
        cohort_name : str
            Name of external cohort
        
        Returns
        -------
        results : dict
            Validation metrics and performance comparison
        """
        print("\n" + "="*70)
        print(f"EXTERNAL VALIDATION: {cohort_name}")
        print("="*70)
        
        # Train on internal data
        print(f"\n📊 Training on internal cohort...")
        model.fit(X_train, y_train)
        
        # Internal performance
        y_train_pred = model.predict(X_train)
        y_train_prob = model.predict_proba(X_train)[:, 1]
        
        train_acc = accuracy_score(y_train, y_train_pred)
        train_auc = roc_auc_score(y_train, y_train_prob)
        
        # External performance
        print(f"\n📊 Validating on {cohort_name}...")
        y_ext_pred = model.predict(X_external)
        y_ext_prob = model.predict_proba(X_external)[:, 1]
        
        ext_acc = accuracy_score(y_external, y_ext_pred)
        ext_auc = roc_auc_score(y_external, y_ext_prob)
        ext_f1 = f1_score(y_external, y_ext_pred)
        ext_precision = precision_score(y_external, y_ext_pred, zero_division=0)
        ext_recall = recall_score(y_external, y_ext_pred, zero_division=0)
        
        # Performance degradation
        acc_drop = train_acc - ext_acc
        auc_drop = train_auc - ext_auc
        
        print(f"\n🎯 Performance Comparison:")
        print(f"\n  INTERNAL (Training):")
        print(f"    Accuracy: {train_acc:.4f}")
        print(f"    ROC-AUC:  {train_auc:.4f}")
        
        print(f"\n  EXTERNAL ({cohort_name}):")
        print(f"    Accuracy:  {ext_acc:.4f}")
        print(f"    ROC-AUC:   {ext_auc:.4f}")
        print(f"    Precision: {ext_precision:.4f}")
        print(f"    Recall:    {ext_recall:.4f}")
        print(f"    F1-Score:  {ext_f1:.4f}")
        
        print(f"\n  DEGRADATION:")
        print(f"    Accuracy drop: {acc_drop:+.4f}", end="")
        if abs(acc_drop) < 0.05:
            print(f" ✓ (Excellent)")
        elif abs(acc_drop) < 0.10:
            print(f" • (Good)")
        else:
            print(f" ⚠️  (Concerning)")
        
        print(f"    AUC drop:      {auc_drop:+.4f}", end="")
        if abs(auc_drop) < 0.05:
            print(f" ✓ (Excellent)")
        elif abs(auc_drop) < 0.10:
            print(f" • (Good)")
        else:
            print(f" ⚠️  (Concerning)")
        
        # Confusion matrix
        cm = confusion_matrix(y_external, y_ext_pred)
        print(f"\n  CONFUSION MATRIX:")
        print(f"    TN={cm[0,0]:4d}  FP={cm[0,1]:4d}")
        print(f"    FN={cm[1,0]:4d}  TP={cm[1,1]:4d}")
        
        print("\n" + "="*70)
        
        return {
            'internal_accuracy': train_acc,
            'internal_auc': train_auc,
            'external_accuracy': ext_acc,
            'external_auc': ext_auc,
            'external_f1': ext_f1,
            'external_precision': ext_precision,
            'external_recall': ext_recall,
            'accuracy_drop': acc_drop,
            'auc_drop': auc_drop,
            'confusion_matrix': cm,
            'predictions': (y_external, y_ext_pred, y_ext_prob)
        }
    
    def plot_external_validation(self, internal_results, external_results, 
                                cohort_names):
        """
        Visualize internal vs external performance.
        
        Parameters
        ----------
        internal_results : dict
            Internal validation results
        external_results : list of dicts
            External validation results for multiple cohorts
        cohort_names : list
            Names of external cohorts
        """
        fig, axes = plt.subplots(1, 3, figsize=(18, 5))
        
        # Plot 1: ROC curves
        ax = axes[0]
        
        # Internal ROC
        fpr_int, tpr_int, _ = roc_curve(internal_results['y_true'], 
                                        internal_results['y_prob'])
        ax.plot(fpr_int, tpr_int, 'b-', linewidth=2.5, 
               label=f"Internal (AUC={internal_results['auc']:.3f})")
        
        # External ROCs
        colors = plt.cm.Set2(np.linspace(0, 1, len(external_results)))
        for i, (ext_res, name, color) in enumerate(zip(external_results, 
                                                       cohort_names, colors)):
            y_true, y_pred, y_prob = ext_res['predictions']
            fpr, tpr, _ = roc_curve(y_true, y_prob)
            ax.plot(fpr, tpr, color=color, linewidth=2, linestyle='--',
                   label=f"{name} (AUC={ext_res['external_auc']:.3f})")
        
        ax.plot([0,1], [0,1], 'k--', alpha=0.3, label='Random')
        ax.set_xlabel('False Positive Rate', fontweight='bold', fontsize=12)
        ax.set_ylabel('True Positive Rate', fontweight='bold', fontsize=12)
        ax.set_title('ROC Curves: Internal vs External', fontweight='bold', fontsize=14)
        ax.legend(loc='lower right')
        ax.grid(alpha=0.3)
        
        # Plot 2: Performance metrics comparison
        ax = axes[1]
        
        metrics = ['Accuracy', 'AUC', 'F1-Score', 'Precision', 'Recall']
        x = np.arange(len(metrics))
        width = 0.15
        
        # Internal
        int_values = [
            internal_results['accuracy'],
            internal_results['auc'],
            internal_results.get('f1', 0),
            internal_results.get('precision', 0),
            internal_results.get('recall', 0)
        ]
        ax.bar(x - width*len(external_results)/2, int_values, width, 
              label='Internal', color='steelblue', edgecolor='black')
        
        # External cohorts
        for i, (ext_res, name, color) in enumerate(zip(external_results, 
                                                       cohort_names, colors)):
            ext_values = [
                ext_res['external_accuracy'],
                ext_res['external_auc'],
                ext_res['external_f1'],
                ext_res['external_precision'],
                ext_res['external_recall']
            ]
            offset = width * (i - len(external_results)/2 + 1)
            ax.bar(x + offset, ext_values, width, label=name, 
                  color=color, edgecolor='black', alpha=0.8)
        
        ax.set_ylabel('Score', fontweight='bold', fontsize=12)
        ax.set_title('Performance Metrics Comparison', fontweight='bold', fontsize=14)
        ax.set_xticks(x)
        ax.set_xticklabels(metrics, rotation=45, ha='right')
        ax.legend()
        ax.set_ylim([0, 1.05])
        ax.grid(axis='y', alpha=0.3)
        
        # Plot 3: Performance degradation
        ax = axes[2]
        
        degradation_data = []
        for ext_res, name in zip(external_results, cohort_names):
            degradation_data.append({
                'Cohort': name,
                'Accuracy Drop': ext_res['accuracy_drop'],
                'AUC Drop': ext_res['auc_drop']
            })
        
        deg_df = pd.DataFrame(degradation_data)
        
        x = np.arange(len(cohort_names))
        width = 0.35
        
        ax.bar(x - width/2, deg_df['Accuracy Drop'], width, 
              label='Accuracy Drop', color='coral', edgecolor='black')
        ax.bar(x + width/2, deg_df['AUC Drop'], width,
              label='AUC Drop', color='skyblue', edgecolor='black')
        
        ax.axhline(0, color='black', linestyle='-', linewidth=1)
        ax.axhline(-0.05, color='green', linestyle='--', alpha=0.5, 
                  label='Excellent (<0.05)')
        ax.axhline(-0.10, color='orange', linestyle='--', alpha=0.5,
                  label='Good (<0.10)')
        
        ax.set_ylabel('Performance Drop', fontweight='bold', fontsize=12)
        ax.set_title('Generalization Performance', fontweight='bold', fontsize=14)
        ax.set_xticks(x)
        ax.set_xticklabels(cohort_names, rotation=45, ha='right')
        ax.legend()
        ax.grid(axis='y', alpha=0.3)
        
        plt.tight_layout()
        plt.show()

# Example usage
print("\n" + "="*70)
print("EXAMPLE: EXTERNAL COHORT VALIDATION")
print("="*70)

# Simulate internal cohort (Hospital A)
np.random.seed(42)
n_train = 300
X_train = np.random.randn(n_train, 50)
informative = X_train[:, :10] @ np.random.randn(10)
y_train = (informative + np.random.randn(n_train)*0.5 > 0).astype(int)

# Simulate external cohorts
# Cohort 1: Similar distribution (Hospital B)
n_ext1 = 150
X_ext1 = np.random.randn(n_ext1, 50)
informative1 = X_ext1[:, :10] @ np.random.randn(10)  # Different signal
y_ext1 = (informative1 + np.random.randn(n_ext1)*0.6 > 0).astype(int)

# Cohort 2: Distribution shift (Different platform)
n_ext2 = 120
X_ext2 = np.random.randn(n_ext2, 50) + 0.5  # Systematic shift
informative2 = X_ext2[:, :10] @ np.random.randn(10)
y_ext2 = (informative2 + np.random.randn(n_ext2)*0.7 > 0).astype(int)

# Model
model = RandomForestClassifier(n_estimators=100, random_state=42)

# Validator
validator = ExternalValidator()

# Internal performance (for comparison)
model.fit(X_train, y_train)
y_train_pred = model.predict(X_train)
y_train_prob = model.predict_proba(X_train)[:, 1]

internal_results = {
    'y_true': y_train,
    'y_pred': y_train_pred,
    'y_prob': y_train_prob,
    'accuracy': accuracy_score(y_train, y_train_pred),
    'auc': roc_auc_score(y_train, y_train_prob),
    'f1': f1_score(y_train, y_train_pred),
    'precision': precision_score(y_train, y_train_pred, zero_division=0),
    'recall': recall_score(y_train, y_train_pred, zero_division=0)
}

# External validation
ext1_results = validator.validate_external_cohort(
    model, X_train, y_train, X_ext1, y_ext1, 
    cohort_name="Hospital B"
)

ext2_results = validator.validate_external_cohort(
    model, X_train, y_train, X_ext2, y_ext2,
    cohort_name="Platform2"
)

# Visualize
validator.plot_external_validation(
    internal_results,
    [ext1_results, ext2_results],
    ['Hospital B', 'Platform2']
)
