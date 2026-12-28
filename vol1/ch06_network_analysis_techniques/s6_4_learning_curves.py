# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.4 Machine Learning in Predictive Modeling > 6.4.4 Model Validation and Cross-Validation > Learning Curves
# Source file: section_6_4_machine_learning_predictive.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from sklearn.preprocessing import StandardScaler

import numpy as np
import matplotlib.pyplot as plt

from sklearn.model_selection import learning_curve

def plot_learning_curve(X, y, model, title='Learning Curve'):
    """
    Plot learning curve to diagnose bias/variance.
    """
    train_sizes, train_scores, val_scores = learning_curve(
        model, X, y, cv=5, scoring='roc_auc',
        train_sizes=np.linspace(0.1, 1.0, 10), n_jobs=-1
    )
    
    train_mean = np.mean(train_scores, axis=1)
    train_std = np.std(train_scores, axis=1)
    val_mean = np.mean(val_scores, axis=1)
    val_std = np.std(val_scores, axis=1)
    
    plt.figure(figsize=(10, 6))
    
    plt.plot(train_sizes, train_mean, 'o-', color='blue', linewidth=2, 
             label='Training score')
    plt.fill_between(train_sizes, train_mean - train_std, train_mean + train_std,
                     alpha=0.2, color='blue')
    
    plt.plot(train_sizes, val_mean, 'o-', color='red', linewidth=2,
             label='Cross-validation score')
    plt.fill_between(train_sizes, val_mean - val_std, val_mean + val_std,
                     alpha=0.2, color='red')
    
    plt.xlabel('Training Set Size', fontsize=12)
    plt.ylabel('AUC Score', fontsize=12)
    plt.title(title, fontsize=14, fontweight='bold')
    plt.legend(loc='lower right', fontsize=11)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()

# Plot learning curve
scaler = StandardScaler()
X_drug_scaled = scaler.fit_transform(X_drug)
plot_learning_curve(X_drug_scaled, y_drug, rf_model, 
                   title='Learning Curve: Random Forest (Drug Response)')
