# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.5 Experimental Validation > 10.5.3 Step 13: Biomarker Validation and Clinical Translation > 13.3 Statistical Validation
# Source file: chapter_10_section_5_experimental_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

def evaluate_biomarker(true_labels, biomarker_values, threshold=None):
    """
    Evaluate biomarker performance as diagnostic/predictive tool
    
    Parameters:
    -----------
    true_labels : array
        True disease status (0=negative, 1=positive)
    biomarker_values : array
        Measured biomarker levels
    threshold : float
        Classification threshold (if None, optimize via ROC)
        
    Returns:
    --------
    dict : Performance metrics
    """
    from sklearn.metrics import roc_curve, auc, confusion_matrix
    
    # Calculate ROC curve
    fpr, tpr, thresholds = roc_curve(true_labels, biomarker_values)
    roc_auc = auc(fpr, tpr)
    
    # Find optimal threshold (Youden's index)
    if threshold is None:
        youden_index = tpr - fpr
        optimal_idx = np.argmax(youden_index)
        threshold = thresholds[optimal_idx]
    
    # Classify based on threshold
    predictions = (biomarker_values >= threshold).astype(int)
    
    # Confusion matrix
    tn, fp, fn, tp = confusion_matrix(true_labels, predictions).ravel()
    
    # Calculate metrics
    sensitivity = tp / (tp + fn)  # True Positive Rate
    specificity = tn / (tn + fp)  # True Negative Rate
    ppv = tp / (tp + fp)  # Positive Predictive Value
    npv = tn / (tn + fn)  # Negative Predictive Value
    accuracy = (tp + tn) / (tp + tn + fp + fn)
    
    results = {
        'AUC': roc_auc,
        'Threshold': threshold,
        'Sensitivity': sensitivity,
        'Specificity': specificity,
        'PPV': ppv,
        'NPV': npv,
        'Accuracy': accuracy,
        'TP': tp, 'TN': tn, 'FP': fp, 'FN': fn
    }
    
    print(f"✅ Biomarker Performance:")
    print(f"   - AUC: {roc_auc:.3f}")
    print(f"   - Optimal Threshold: {threshold:.2f}")
    print(f"   - Sensitivity: {sensitivity:.1%}")
    print(f"   - Specificity: {specificity:.1%}")
    print(f"   - Accuracy: {accuracy:.1%}")
    
    # Plot ROC curve
    fig, ax = plt.subplots(figsize=(6, 6))
    
    ax.plot(fpr, tpr, color='#4472C4', linewidth=2,
            label=f'ROC curve (AUC = {roc_auc:.3f})')
    ax.plot([0, 1], [0, 1], 'k--', linewidth=1, label='Random classifier')
    
    # Mark optimal point
    optimal_fpr = fpr[optimal_idx]
    optimal_tpr = tpr[optimal_idx]
    ax.plot(optimal_fpr, optimal_tpr, 'ro', markersize=10,
            label=f'Optimal threshold = {threshold:.2f}')
    
    ax.set_xlabel('False Positive Rate (1 - Specificity)', 
                  fontsize=12, fontweight='bold')
    ax.set_ylabel('True Positive Rate (Sensitivity)', 
                  fontsize=12, fontweight='bold')
    ax.set_title('ROC Curve - Biomarker Performance', 
                 fontsize=14, fontweight='bold')
    ax.legend(loc='lower right')
    ax.grid(True, alpha=0.3)
    
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig('biomarker_ROC_curve.png', dpi=300, bbox_inches='tight')
    
    return results, fig

# Example:
# true_disease = np.array([0,0,0,1,1,1,0,0,1,1,1,1,0,0,0,1,1,1])
# p_ampk_levels = np.array([10,12,8,45,67,52,15,9,58,71,63,49,11,14,7,55,68,61])
# results, fig = evaluate_biomarker(true_disease, p_ampk_levels)
