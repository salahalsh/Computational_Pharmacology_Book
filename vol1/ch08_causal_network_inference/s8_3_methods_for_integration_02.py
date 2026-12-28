# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.3 Interventional Data Integration > 8.3.5 Integration with Network Inference > Methods for Integration
# Source file: section_8_3_interventional_data_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from scipy import stats

def learn_causal_network_with_interventions(expression_data, perturbations, 
                                           observational_edges):
    """
    Learn causal network combining observational and interventional data.
    
    Strategy:
    1. Start with undirected edges from observational data
    2. Use perturbations to orient edges (X→Y if perturbing X changes Y)
    3. Return directed causal network
    
    Parameters
    ----------
    expression_data : ndarray
        Expression matrix (cells × genes)
    perturbations : array-like
        Perturbation labels
    observational_edges : list
        List of (gene_i, gene_j) tuples (undirected)
    
    Returns
    -------
    causal_edges : list
        List of (source, target) tuples (directed)
    """
    causal_edges = []
    
    for gene_i, gene_j in observational_edges:
        # Test X→Y: Does perturbing X change Y?
        direction_XY = test_perturbation_effect(
            expression_data, perturbations, 
            perturbation=gene_i, target=gene_j
        )
        
        # Test Y→X: Does perturbing Y change X?
        direction_YX = test_perturbation_effect(
            expression_data, perturbations, 
            perturbation=gene_j, target=gene_i
        )
        
        # Orient edge based on evidence
        if direction_XY and not direction_YX:
            causal_edges.append((gene_i, gene_j))  # X → Y
        elif direction_YX and not direction_XY:
            causal_edges.append((gene_j, gene_i))  # Y → X
        elif direction_XY and direction_YX:
            # Bidirectional or feedback
            causal_edges.append((gene_i, gene_j))
            causal_edges.append((gene_j, gene_i))
        # else: Cannot orient (no perturbation data)
    
    return causal_edges

def test_perturbation_effect(expression, perturbations, perturbation, target):
    """Test if perturbing source affects target."""
    pert_mask = perturbations == perturbation
    ctrl_mask = perturbations == 'Non-targeting'
    
    if pert_mask.sum() < 10 or ctrl_mask.sum() < 10:
        return False
    
    # Get target gene index (simplified)
    target_idx = 0  # Would lookup actual index
    
    pert_expr = expression[pert_mask, target_idx]
    ctrl_expr = expression[ctrl_mask, target_idx]
    
    _, p_val = stats.mannwhitneyu(pert_expr, ctrl_expr)
    
    return p_val < 0.05
