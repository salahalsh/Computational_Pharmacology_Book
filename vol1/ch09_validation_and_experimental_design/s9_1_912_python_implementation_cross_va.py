# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.1 In Silico Validation Strategies > 9.1.2 Python Implementation: Cross-Validation Methods
# Source file: section_9_1_in_silico_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
from sklearn.model_selection import (
    KFold, StratifiedKFold, LeaveOneOut, 
    cross_val_score, cross_validate
)
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    accuracy_score, precision_score, recall_score, 
    f1_score, roc_auc_score, confusion_matrix
)
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

class NetworkPharmacologyValidator:
    """
    Comprehensive validation suite for network pharmacology predictions.
    
    Implements cross-validation, bootstrapping, and permutation testing
    for drug-target prediction, biomarker validation, and network analysis.
    """
    
    def __init__(self, random_state=42):
        self.random_state = random_state
        np.random.seed(random_state)
    
    def k_fold_cv(self, X, y, model, k=5, stratified=True, 
                  metrics=['accuracy', 'precision', 'recall', 'f1', 'roc_auc']):
        """
        K-fold cross-validation with comprehensive metrics.
        
        Parameters
        ----------
        X : array-like, shape (n_samples, n_features)
            Feature matrix
        y : array-like, shape (n_samples,)
            Target labels
        model : estimator
            Scikit-learn compatible model
        k : int
            Number of folds (default: 5)
        stratified : bool
            Use stratified sampling for imbalanced data
        metrics : list
            Metrics to compute
        
        Returns
        -------
        results : dict
            Cross-validation results with mean ± std for each metric
        """
        print("\n" + "="*70)
        print(f"{'STRATIFIED ' if stratified else ''}{k}-FOLD CROSS-VALIDATION")
        print("="*70)
        
        # Select cross-validator
        if stratified:
            cv = StratifiedKFold(n_splits=k, shuffle=True, random_state=self.random_state)
            print(f"\n📊 Stratified {k}-fold CV (maintains class balance)")
        else:
            cv = KFold(n_splits=k, shuffle=True, random_state=self.random_state)
            print(f"\n📊 Standard {k}-fold CV")
        
        # Cross-validation
        cv_results = cross_validate(
            model, X, y, cv=cv,
            scoring={m: m for m in metrics},
            return_train_score=True,
            n_jobs=-1
        )
        
        # Compute statistics
        results = {}
        
        print(f"\n🎯 Cross-Validation Results:")
        print(f"  Dataset: {X.shape[0]} samples, {X.shape[1]} features")
        print(f"  Folds: {k}")
        
        for metric in metrics:
            train_scores = cv_results[f'train_{metric}']
            test_scores = cv_results[f'test_{metric}']
            
            results[metric] = {
                'train_mean': np.mean(train_scores),
                'train_std': np.std(train_scores),
                'test_mean': np.mean(test_scores),
                'test_std': np.std(test_scores),
                'train_scores': train_scores,
                'test_scores': test_scores
            }
            
            # Detect overfitting
            gap = results[metric]['train_mean'] - results[metric]['test_mean']
            
            print(f"\n  {metric.upper()}:")
            print(f"    Training:   {results[metric]['train_mean']:.4f} ± {results[metric]['train_std']:.4f}")
            print(f"    Validation: {results[metric]['test_mean']:.4f} ± {results[metric]['test_std']:.4f}")
            print(f"    Gap:        {gap:.4f}", end="")
            
            if gap > 0.15:
                print(f" ⚠️  (High overfitting)")
            elif gap > 0.05:
                print(f" •  (Moderate overfitting)")
            else:
                print(f" ✓  (Good generalization)")
        
        print("\n" + "="*70)
        
        return results
    
    def leave_one_out_cv(self, X, y, model):
        """
        Leave-one-out cross-validation (LOOCV).
        
        Suitable for small datasets (n < 100).
        
        Parameters
        ----------
        X : array-like
            Features
        y : array-like
            Labels
        model : estimator
            Model to validate
        
        Returns
        -------
        results : dict
            LOOCV performance metrics
        """
        print("\n" + "="*70)
        print("LEAVE-ONE-OUT CROSS-VALIDATION (LOOCV)")
        print("="*70)
        
        n_samples = X.shape[0]
        
        if n_samples > 200:
            print(f"\n⚠️  Warning: LOOCV with n={n_samples} is computationally expensive")
            print(f"   Consider using k-fold CV instead")
        
        loo = LeaveOneOut()
        
        # Perform LOOCV
        y_true = []
        y_pred = []
        y_prob = []
        
        print(f"\n📊 Training {n_samples} models (one per sample)...")
        
        for i, (train_idx, test_idx) in enumerate(loo.split(X)):
            X_train, X_test = X[train_idx], X[test_idx]
            y_train, y_test = y[train_idx], y[test_idx]
            
            model.fit(X_train, y_train)
            pred = model.predict(X_test)[0]
            
            # Get probability if available
            if hasattr(model, 'predict_proba'):
                prob = model.predict_proba(X_test)[0, 1]
            else:
                prob = pred
            
            y_true.append(y_test[0])
            y_pred.append(pred)
            y_prob.append(prob)
            
            if (i+1) % 20 == 0:
                print(f"  Progress: {i+1}/{n_samples} models trained")
        
        y_true = np.array(y_true)
        y_pred = np.array(y_pred)
        y_prob = np.array(y_prob)
        
        # Compute metrics
        accuracy = accuracy_score(y_true, y_pred)
        precision = precision_score(y_true, y_pred, average='binary', zero_division=0)
        recall = recall_score(y_true, y_pred, average='binary', zero_division=0)
        f1 = f1_score(y_true, y_pred, average='binary', zero_division=0)
        
        # AUC if probabilities available
        if len(np.unique(y_prob)) > 1:
            auc = roc_auc_score(y_true, y_prob)
        else:
            auc = None
        
        # Confusion matrix
        cm = confusion_matrix(y_true, y_pred)
        
        print(f"\n🎯 LOOCV Results:")
        print(f"  Accuracy:  {accuracy:.4f}")
        print(f"  Precision: {precision:.4f}")
        print(f"  Recall:    {recall:.4f}")
        print(f"  F1-Score:  {f1:.4f}")
        if auc:
            print(f"  ROC-AUC:   {auc:.4f}")
        
        print(f"\n📈 Confusion Matrix:")
        print(f"  TN={cm[0,0]}, FP={cm[0,1]}")
        print(f"  FN={cm[1,0]}, TP={cm[1,1]}")
        
        print("\n" + "="*70)
        
        return {
            'accuracy': accuracy,
            'precision': precision,
            'recall': recall,
            'f1': f1,
            'roc_auc': auc,
            'confusion_matrix': cm,
            'predictions': (y_true, y_pred, y_prob)
        }
    
    def nested_cv(self, X, y, model_class, param_grid, 
                  outer_folds=5, inner_folds=5):
        """
        Nested cross-validation for unbiased hyperparameter tuning.
        
        Outer loop: Performance estimation
        Inner loop: Hyperparameter selection
        
        Parameters
        ----------
        X, y : arrays
            Data
        model_class : class
            Model class (e.g., RandomForestClassifier)
        param_grid : dict
            Hyperparameter grid for tuning
        outer_folds, inner_folds : int
            Number of folds
        
        Returns
        -------
        results : dict
            Nested CV results with unbiased performance estimate
        """
        print("\n" + "="*70)
        print("NESTED CROSS-VALIDATION")
        print("="*70)
        
        from sklearn.model_selection import GridSearchCV
        
        outer_cv = StratifiedKFold(n_splits=outer_folds, shuffle=True, 
                                   random_state=self.random_state)
        
        outer_scores = []
        best_params_list = []
        
        print(f"\n📊 Outer loop: {outer_folds}-fold CV (performance estimation)")
        print(f"📊 Inner loop: {inner_folds}-fold CV (hyperparameter tuning)")
        print(f"\n🔧 Hyperparameter grid: {param_grid}")
        
        for fold, (train_idx, test_idx) in enumerate(outer_cv.split(X, y), 1):
            X_train, X_test = X[train_idx], X[test_idx]
            y_train, y_test = y[train_idx], y[test_idx]
            
            # Inner loop: hyperparameter tuning
            inner_cv = StratifiedKFold(n_splits=inner_folds, shuffle=True,
                                      random_state=self.random_state)
            
            grid_search = GridSearchCV(
                model_class(), param_grid, cv=inner_cv,
                scoring='roc_auc', n_jobs=-1
            )
            
            grid_search.fit(X_train, y_train)
            
            # Best model from inner CV
            best_model = grid_search.best_estimator_
            best_params = grid_search.best_params_
            
            # Evaluate on outer test set
            y_pred = best_model.predict(X_test)
            y_prob = best_model.predict_proba(X_test)[:, 1]
            
            score = roc_auc_score(y_test, y_prob)
            outer_scores.append(score)
            best_params_list.append(best_params)
            
            print(f"\nOuter Fold {fold}:")
            print(f"  Best params: {best_params}")
            print(f"  Test AUC: {score:.4f}")
        
        outer_scores = np.array(outer_scores)
        
        print(f"\n🎯 Nested CV Performance (Unbiased):")
        print(f"  Mean AUC: {outer_scores.mean():.4f} ± {outer_scores.std():.4f}")
        print(f"  Range: [{outer_scores.min():.4f}, {outer_scores.max():.4f}]")
        
        # Most common best parameters
        from collections import Counter
        param_counts = Counter([str(p) for p in best_params_list])
        most_common_params = eval(param_counts.most_common(1)[0][0])
        
        print(f"\n🔧 Most Common Best Parameters:")
        for param, value in most_common_params.items():
            print(f"  {param}: {value}")
        
        print("\n" + "="*70)
        
        return {
            'outer_scores': outer_scores,
            'mean_auc': outer_scores.mean(),
            'std_auc': outer_scores.std(),
            'best_params_list': best_params_list,
            'most_common_params': most_common_params
        }
    
    def bootstrap_validation(self, X, y, model, n_iterations=1000, 
                            ci_level=0.95):
        """
        Bootstrap resampling for confidence intervals.
        
        Parameters
        ----------
        X, y : arrays
            Data
        model : estimator
            Model to validate
        n_iterations : int
            Number of bootstrap iterations
        ci_level : float
            Confidence interval level (default: 0.95)
        
        Returns
        -------
        results : dict
            Bootstrap statistics with confidence intervals
        """
        print("\n" + "="*70)
        print("BOOTSTRAP VALIDATION")
        print("="*70)
        
        n_samples = X.shape[0]
        
        print(f"\n📊 Bootstrap resampling:")
        print(f"  Iterations: {n_iterations}")
        print(f"  Sample size: {n_samples}")
        print(f"  Confidence level: {ci_level*100}%")
        
        accuracies = []
        aucs = []
        
        print(f"\n🔄 Running {n_iterations} bootstrap iterations...")
        
        for i in range(n_iterations):
            # Bootstrap sample (with replacement)
            boot_idx = np.random.choice(n_samples, size=n_samples, replace=True)
            X_boot = X[boot_idx]
            y_boot = y[boot_idx]
            
            # Out-of-bag samples
            oob_idx = np.array([i for i in range(n_samples) if i not in boot_idx])
            
            if len(oob_idx) == 0:
                continue
            
            X_oob = X[oob_idx]
            y_oob = y[oob_idx]
            
            # Train on bootstrap, test on OOB
            model.fit(X_boot, y_boot)
            y_pred = model.predict(X_oob)
            
            acc = accuracy_score(y_oob, y_pred)
            accuracies.append(acc)
            
            if hasattr(model, 'predict_proba') and len(np.unique(y_oob)) > 1:
                y_prob = model.predict_proba(X_oob)[:, 1]
                try:
                    auc = roc_auc_score(y_oob, y_prob)
                    aucs.append(auc)
                except:
                    pass
            
            if (i+1) % 200 == 0:
                print(f"  Progress: {i+1}/{n_iterations} iterations")
        
        accuracies = np.array(accuracies)
        aucs = np.array(aucs) if aucs else None
        
        # Compute confidence intervals
        alpha = 1 - ci_level
        
        acc_mean = np.mean(accuracies)
        acc_ci = np.percentile(accuracies, [alpha/2*100, (1-alpha/2)*100])
        
        print(f"\n🎯 Bootstrap Results:")
        print(f"\n  ACCURACY:")
        print(f"    Mean: {acc_mean:.4f}")
        print(f"    {ci_level*100}% CI: [{acc_ci[0]:.4f}, {acc_ci[1]:.4f}]")
        print(f"    Std Dev: {np.std(accuracies):.4f}")
        
        if aucs is not None and len(aucs) > 0:
            auc_mean = np.mean(aucs)
            auc_ci = np.percentile(aucs, [alpha/2*100, (1-alpha/2)*100])
            
            print(f"\n  ROC-AUC:")
            print(f"    Mean: {auc_mean:.4f}")
            print(f"    {ci_level*100}% CI: [{auc_ci[0]:.4f}, {auc_ci[1]:.4f}]")
            print(f"    Std Dev: {np.std(aucs):.4f}")
        
        print("\n" + "="*70)
        
        return {
            'accuracies': accuracies,
            'accuracy_mean': acc_mean,
            'accuracy_ci': acc_ci,
            'aucs': aucs,
            'auc_mean': auc_mean if aucs is not None else None,
            'auc_ci': auc_ci if aucs is not None else None
        }

# Example usage
print("\n" + "="*70)
print("EXAMPLE: DRUG-TARGET PREDICTION VALIDATION")
print("="*70)

# Simulate drug-target interaction data
np.random.seed(42)
n_samples = 200
n_features = 50

# Features: molecular descriptors
X = np.random.randn(n_samples, n_features)

# Add informative features (first 10 features predict target)
informative_weight = np.random.randn(10)
y_prob = 1 / (1 + np.exp(-(X[:, :10] @ informative_weight + np.random.randn(n_samples)*0.5)))
y = (y_prob > 0.5).astype(int)

print(f"\n📊 Dataset:")
print(f"  Samples: {n_samples}")
print(f"  Features: {n_features}")
print(f"  Positive class: {y.sum()} ({y.mean()*100:.1f}%)")
print(f"  Negative class: {(1-y).sum()} ({(1-y).mean()*100:.1f}%)")

# Initialize validator
validator = NetworkPharmacologyValidator(random_state=42)

# Model
model = RandomForestClassifier(n_estimators=100, random_state=42)

# 1. K-fold cross-validation
cv_results = validator.k_fold_cv(X, y, model, k=5, stratified=True)

# 2. Leave-one-out (on subset for speed)
X_small = X[:50]
y_small = y[:50]
loocv_results = validator.leave_one_out_cv(X_small, y_small, model)

# 3. Nested CV
param_grid = {
    'n_estimators': [50, 100, 200],
    'max_depth': [5, 10, None],
    'min_samples_split': [2, 5]
}

nested_results = validator.nested_cv(X, y, RandomForestClassifier, param_grid,
                                     outer_folds=5, inner_folds=3)

# 4. Bootstrap
bootstrap_results = validator.bootstrap_validation(X, y, model, n_iterations=1000)
