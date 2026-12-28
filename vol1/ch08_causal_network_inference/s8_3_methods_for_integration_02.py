# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.3 Interventional Data Integration > 8.3.5 Integration with Network Inference > Methods for Integration
# Source file: section_8_3_interventional_data_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from scipy import stats

def learn_causal_network_with_interventions(expression_data, perturbations,
                                           observational_edges, gene_names):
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
    gene_names : sequence of str
        Column labels of expression_data, so a gene name can be resolved to its
        column. Without this the test cannot know which gene it is reading.
    
    Returns
    -------
    causal_edges : list
        List of (source, target) tuples (directed)
    untested : list
        Directions the screen could not test, as (source, target). An edge in
        causal_edges whose reverse appears here is supported in the direction
        drawn but was never checked for feedback.
    """
    causal_edges = []
    # directions that were never tested, because the gene was not in the screen
    untested = []

    for gene_i, gene_j in observational_edges:
        # Test X→Y: Does perturbing X change Y?
        direction_XY = test_perturbation_effect(
            expression_data, perturbations, gene_names,
            perturbation=gene_i, target=gene_j
        )
        
        # Test Y→X: Does perturbing Y change X?
        direction_YX = test_perturbation_effect(
            expression_data, perturbations, gene_names,
            perturbation=gene_j, target=gene_i
        )
        
        # Orient on positive evidence only. A True means an intervention on one
        # gene moved the other, which is evidence for that direction. A None
        # means the screen could not ask, and it must never be read as a tested
        # negative: that was the original fault, where an edge got oriented
        # because one of its genes was simply absent from the screen.
        if direction_XY and direction_YX:
            causal_edges.append((gene_i, gene_j))   # feedback, both ways
            causal_edges.append((gene_j, gene_i))
        elif direction_XY:
            causal_edges.append((gene_i, gene_j))   # X -> Y
            if direction_YX is None:
                untested.append((gene_j, gene_i))
        elif direction_YX:
            causal_edges.append((gene_j, gene_i))   # Y -> X
            if direction_XY is None:
                untested.append((gene_i, gene_j))
        # else: both tested-negative, or neither testable; leave unoriented

    return causal_edges, untested

def test_perturbation_effect(expression, perturbations, gene_names,
                             perturbation, target):
    """Test whether perturbing `perturbation` shifts expression of `target`.

    Returns True (shifted), False (tested, no shift) or None (not testable).
    The three are distinct: None means this screen cannot answer the question,
    usually because the gene was never perturbed or the arm is too small, and
    treating it as False would let an edge be oriented by what is missing from
    the data rather than by what the data show.

    The p-value is used raw, at 0.05 per test and with no correction across
    edges, so on a network of any size some edges will be oriented by chance.
    Apply a correction across the whole edge list before reading the result.
    """
    pert_mask = perturbations == perturbation
    ctrl_mask = perturbations == 'Non-targeting'

    if pert_mask.sum() < 10 or ctrl_mask.sum() < 10:
        return None

    # Resolve the target gene to its column. The earlier version hard-coded
    # index 0, so every call read the same gene and ignored its own `target`.
    try:
        target_idx = list(gene_names).index(target)
    except ValueError:
        return None

    pert_expr = expression[pert_mask, target_idx]
    ctrl_expr = expression[ctrl_mask, target_idx]

    _, p_val = stats.mannwhitneyu(pert_expr, ctrl_expr)

    return bool(p_val < 0.05)
