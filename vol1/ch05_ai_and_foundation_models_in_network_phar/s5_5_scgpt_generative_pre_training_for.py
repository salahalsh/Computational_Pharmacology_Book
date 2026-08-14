# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.5 Foundation Models for Multi-Omics Integration > 5.5.3 Single-Cell Transcriptomic Foundation Models > scGPT: Generative Pre-Training for Single-Cell
# Source file: section_5_5_foundation_models_multiomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Schematic pseudocode - API names are illustrative, not the real scgpt interface
from scgpt import scGPT
import scanpy as sc
import numpy as np
import torch

# Load pre-trained scGPT
model = scGPT.load_pretrained("scGPT_human")

# Load single-cell data
adata = sc.read_h5ad("pbmc_10k.h5ad")  # Peripheral blood mononuclear cells

# Preprocess
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000)

# Get cell embeddings from scGPT
def get_cell_embeddings(adata, model):
    """
    Generate cell embeddings using scGPT.
    
    Args:
        adata: AnnData object with single-cell expression
        model: Pre-trained scGPT model
    
    Returns:
        Cell embeddings [n_cells, embedding_dim]
    """
    # Prepare input: gene IDs + expression values
    gene_ids = adata.var_names.tolist()
    expression_matrix = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X
    
    embeddings = []
    for cell_idx in range(adata.n_obs):
        cell_expression = expression_matrix[cell_idx, :]
        
        # Bin expression values
        binned_expr = model.bin_expression(cell_expression)
        
        # Get embedding
        with torch.no_grad():
            cell_emb = model.encode(gene_ids, binned_expr)
        
        embeddings.append(cell_emb.cpu().numpy())
    
    return np.array(embeddings)

# Generate embeddings
cell_embeddings = get_cell_embeddings(adata, model)
adata.obsm['X_scgpt'] = cell_embeddings

# Clustering and visualization
sc.pp.neighbors(adata, use_rep='X_scgpt')
sc.tl.leiden(adata, resolution=0.5)
sc.tl.umap(adata)

# Cell type annotation (zero-shot)
cell_type_predictions = model.predict_cell_type(cell_embeddings)
adata.obs['predicted_cell_type'] = cell_type_predictions

# Plot
sc.pl.umap(adata, color=['leiden', 'predicted_cell_type'])
