# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.4 Machine Learning in Predictive Modeling > 6.4.4 Model Validation and Cross-Validation > K-Fold Cross-Validation
# Source file: section_6_4_machine_learning_predictive.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import RandomForestClassifier

import numpy as np

from sklearn.model_selection import StratifiedKFold
import warnings
warnings.filterwarnings('ignore')

def perform_kfold_validation(X, y, model, n_splits=5, random_state=42):
    """
    Perform stratified k-fold cross-validation.
    
    Returns:
        Cross-validation scores and predictions
    """
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=random_state)
    
    cv_scores = []
    all_y_true = []
    all_y_pred = []
    all_y_proba = []
    
    for fold, (train_idx, val_idx) in enumerate(skf.split(X, y)):
        X_train, X_val = X[train_idx], X[val_idx]
        y_train, y_val = y[train_idx], y[val_idx]
        
        # Standardize
        scaler = StandardScaler()
        X_train_scaled = scaler.fit_transform(X_train)
        X_val_scaled = scaler.transform(X_val)
        
        # Train
        model.fit(X_train_scaled, y_train)
        
        # Predict
        y_pred = model.predict(X_val_scaled)
        y_proba = model.predict_proba(X_val_scaled)[:, 1]
        
        # Score
        auc_score = roc_auc_score(y_val, y_proba)
        cv_scores.append(auc_score)
        
        # Store
        all_y_true.extend(y_val)
        all_y_pred.extend(y_pred)
        all_y_proba.extend(y_proba)
        
        print(f"Fold {fold+1}: AUC = {auc_score:.3f}")
    
    print(f"\nMean AUC: {np.mean(cv_scores):.3f} (+/- {np.std(cv_scores):.3f})")
    
    return {
        'cv_scores': cv_scores,
        'mean_auc': np.mean(cv_scores),
        'std_auc': np.std(cv_scores),
        'y_true': np.array(all_y_true),
        'y_pred': np.array(all_y_pred),
        'y_proba': np.array(all_y_proba)
    }

# Perform 5-fold CV
print("\n=== 5-Fold Cross-Validation ===")
rf_model = RandomForestClassifier(n_estimators=100, random_state=42)
cv_results = perform_kfold_validation(X_drug, y_drug, rf_model, n_splits=5)

# Overall performance
print(f"\n=== Overall Cross-Validation Performance ===")
print(f"AUC: {roc_auc_score(cv_results['y_true'], cv_results['y_proba']):.3f}")
print(f"Accuracy: {accuracy_score(cv_results['y_true'], cv_results['y_pred']):.3f}")
