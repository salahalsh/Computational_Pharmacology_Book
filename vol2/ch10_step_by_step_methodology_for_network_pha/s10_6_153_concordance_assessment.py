# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.2 Step 15: Integration of Computational and Experimental Data > 15.3 Concordance Assessment
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def assess_concordance(predictions, validations, threshold_pred=0.5, threshold_val=0.5):
    """
    Assess concordance between predictions and validations
    
    Parameters:
    -----------
    predictions : dict
        Binary or continuous predictions {target: score}
    validations : dict
        Binary or continuous validations {target: value}
    threshold_pred : float
        Threshold for binarizing predictions
    threshold_val : float
        Threshold for binarizing validations
        
    Returns:
    --------
    dict : Concordance metrics
    """
    from sklearn.metrics import confusion_matrix, accuracy_score, cohen_kappa_score
    
    # Align data
    common_targets = set(predictions.keys()) & set(validations.keys())
    
    pred_values = np.array([predictions[t] for t in common_targets])
    val_values = np.array([validations[t] for t in common_targets])
    
    # Binarize
    pred_binary = (pred_values >= threshold_pred).astype(int)
    val_binary = (val_values >= threshold_val).astype(int)
    
    # Confusion matrix
    tn, fp, fn, tp = confusion_matrix(val_binary, pred_binary).ravel()
    
    # Metrics
    accuracy = accuracy_score(val_binary, pred_binary)
    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0
    ppv = tp / (tp + fp) if (tp + fp) > 0 else 0
    npv = tn / (tn + fn) if (tn + fn) > 0 else 0
    
    # Cohen's kappa (agreement beyond chance)
    kappa = cohen_kappa_score(val_binary, pred_binary)
    
    results = {
        'n_targets': len(common_targets),
        'true_positives': tp,
        'true_negatives': tn,
        'false_positives': fp,
        'false_negatives': fn,
        'accuracy': accuracy,
        'sensitivity': sensitivity,
        'specificity': specificity,
        'PPV': ppv,
        'NPV': npv,
        'cohens_kappa': kappa
    }
    
    print(f"✅ Concordance Assessment:")
    print(f"   - Targets compared: {len(common_targets)}")
    print(f"   - Accuracy: {accuracy:.1%}")
    print(f"   - Sensitivity (Recall): {sensitivity:.1%}")
    print(f"   - Specificity: {specificity:.1%}")
    print(f"   - Cohen's κ: {kappa:.3f} ({'Strong' if kappa > 0.6 else 'Moderate' if kappa > 0.4 else 'Weak'})")
    
    return results

# Example:
# network_predictions = {'AMPK': 0.9, 'INSR': 0.7, 'IRS1': 0.3, 'PI3K': 0.8, 'AKT1': 0.6}
# experimental_validation = {'AMPK': 0.85, 'INSR': 0.75, 'IRS1': 0.2, 'PI3K': 0.7, 'AKT1': 0.5}
# 
# concordance = assess_concordance(network_predictions, experimental_validation, 
#                                  threshold_pred=0.5, threshold_val=0.5)
