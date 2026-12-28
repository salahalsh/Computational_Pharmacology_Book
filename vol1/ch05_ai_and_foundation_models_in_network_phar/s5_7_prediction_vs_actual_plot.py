# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.7 Model Interpretation and Visualization > Prediction vs. Actual Plot
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from sklearn.metrics import mean_squared_error
from scipy.stats import pearsonr

import matplotlib.pyplot as plt

def plot_predictions(targets, predictions, title="Prediction vs. Actual"):
    """Plot predicted vs. actual affinities"""
    plt.figure(figsize=(8, 6))
    plt.scatter(targets, predictions, alpha=0.5, s=10)
    
    # Perfect prediction line
    min_val = min(targets.min(), predictions.min())
    max_val = max(targets.max(), predictions.max())
    plt.plot([min_val, max_val], [min_val, max_val], 'r--', lw=2, label='Perfect prediction')
    
    plt.xlabel('Actual pKd')
    plt.ylabel('Predicted pKd')
    plt.title(title)
    plt.legend()
    plt.grid(True, alpha=0.3)
    
    # Add metrics
    mse = mean_squared_error(targets, predictions)
    pearson, _ = pearsonr(targets, predictions)
    plt.text(0.05, 0.95, f'MSE: {mse:.4f}\nPearson: {pearson:.4f}',
             transform=plt.gca().transAxes, verticalalignment='top',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    plt.tight_layout()
    plt.savefig('prediction_vs_actual.png', dpi=300)
    plt.show()

# Plot test set predictions
plot_predictions(test_targets, test_preds, title="Test Set: Prediction vs. Actual")
