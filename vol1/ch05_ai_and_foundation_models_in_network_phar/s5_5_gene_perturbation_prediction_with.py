# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.5 Foundation Models for Multi-Omics Integration > 5.5.3 Single-Cell Transcriptomic Foundation Models > Gene Perturbation Prediction with scGPT
# Source file: section_5_5_foundation_models_multiomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def predict_perturbation_effect(model, adata, gene_to_perturb, perturbation_type="knockout"):
    """
    Predict cell state after gene perturbation using scGPT.
    
    Args:
        model: Pre-trained scGPT
        adata: AnnData with single-cell expression
        gene_to_perturb: Gene symbol (e.g., "TP53")
        perturbation_type: "knockout" or "overexpression"
    
    Returns:
        Predicted perturbed cell states
    """
    # Get baseline cell embedding
    baseline_emb = get_cell_embeddings(adata, model)
    
    # Simulate perturbation
    perturbed_adata = adata.copy()
    gene_idx = perturbed_adata.var_names.tolist().index(gene_to_perturb)
    
    if perturbation_type == "knockout":
        perturbed_adata.X[:, gene_idx] = 0  # Set expression to 0
    elif perturbation_type == "overexpression":
        perturbed_adata.X[:, gene_idx] *= 10  # 10x overexpression
    
    # Get perturbed cell embedding
    perturbed_emb = get_cell_embeddings(perturbed_adata, model)
    
    # Compute perturbation effect
    perturbation_effect = perturbed_emb - baseline_emb
    
    # Identify most affected genes
    # Use model's decoder to predict gene expression changes
    predicted_expression_changes = model.decode(perturbation_effect)
    
    return predicted_expression_changes

# Example: Predict effect of TP53 knockout
tp53_ko_effects = predict_perturbation_effect(model, adata, "TP53", "knockout")

# Identify downstream genes most affected
gene_effects = pd.DataFrame({
    'gene': adata.var_names,
    'expression_change': tp53_ko_effects.mean(axis=0)
})
gene_effects = gene_effects.sort_values('expression_change', key=abs, ascending=False)

print("Top 10 genes affected by TP53 knockout:")
print(gene_effects.head(10))
