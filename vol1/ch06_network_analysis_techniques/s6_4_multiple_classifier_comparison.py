# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.4 Machine Learning in Predictive Modeling > 6.4.2 Classification Models for Disease Prediction > Multiple Classifier Comparison
# Source file: section_6_4_machine_learning_predictive.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

from sklearn.model_selection import train_test_split, cross_val_score
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import accuracy_score, roc_auc_score, average_precision_score, classification_report, confusion_matrix
import seaborn as sns

def compare_classifiers(X, y, test_size=0.3, random_state=42):
    """
    Compare multiple classification algorithms.
    
    Returns:
        Dictionary with model performance metrics
    """
    # Split data
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=test_size, random_state=random_state, stratify=y
    )
    
    # Standardize features
    scaler = StandardScaler()
    X_train_scaled = scaler.fit_transform(X_train)
    X_test_scaled = scaler.transform(X_test)
    
    # Define classifiers
    classifiers = {
        'Logistic Regression': LogisticRegression(random_state=random_state, max_iter=1000),
        'Support Vector Machine': SVC(kernel='rbf', probability=True, random_state=random_state),
        'Random Forest': RandomForestClassifier(n_estimators=100, random_state=random_state),
        'Gradient Boosting': GradientBoostingClassifier(n_estimators=100, random_state=random_state),
        'Naive Bayes': GaussianNB(),
        'K-Nearest Neighbors': KNeighborsClassifier(n_neighbors=5)
    }
    
    results = {}
    
    for name, clf in classifiers.items():
        # Train
        clf.fit(X_train_scaled, y_train)
        
        # Predict
        y_pred = clf.predict(X_test_scaled)
        y_pred_proba = clf.predict_proba(X_test_scaled)[:, 1]
        
        # Metrics
        accuracy = accuracy_score(y_test, y_pred)
        auc = roc_auc_score(y_test, y_pred_proba)
        # AUPRC (average precision): report alongside AUROC. AUROC is insensitive to class
        # prevalence and can look strong even when the minority (e.g. responder) class is
        # predicted poorly; AUPRC reflects performance on the positive class and is the
        # more honest summary under imbalance (Saito & Rehmsmeier, 2015).
        auprc = average_precision_score(y_test, y_pred_proba)
        
        # Cross-validation score
        cv_scores = cross_val_score(clf, X_train_scaled, y_train, cv=5, scoring='roc_auc')
        
        results[name] = {
            'model': clf,
            'accuracy': accuracy,
            'auc': auc,
            'auprc': auprc,
            'cv_auc_mean': np.mean(cv_scores),
            'cv_auc_std': np.std(cv_scores),
            'y_test': y_test,
            'y_pred': y_pred,
            'y_pred_proba': y_pred_proba
        }
        
        print(f"\n{name}:")
        print(f"  Accuracy: {accuracy:.3f}")
        print(f"  AUROC: {auc:.3f}")
        print(f"  AUPRC (avg precision): {auprc:.3f}  <- read this when classes are imbalanced")
        print(f"  CV AUC: {np.mean(cv_scores):.3f} (+/- {np.std(cv_scores):.3f})")
    
    return results, scaler

# Compare classifiers
print("=== Comparing Classification Models ===")
results, scaler = compare_classifiers(X, y)

# Find best model
best_model_name = max(results.items(), key=lambda x: x[1]['auc'])[0]
print(f"\n✓ Best model: {best_model_name} (AUC = {results[best_model_name]['auc']:.3f})")
