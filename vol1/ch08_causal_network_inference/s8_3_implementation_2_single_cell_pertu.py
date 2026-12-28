# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.3 Interventional Data Integration > 8.3.2 Python Implementation: CRISPR Screen Analysis > Implementation 2: Single-Cell Perturbation Analysis (Perturb-seq)
# Source file: section_8_3_interventional_data_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from statsmodels.stats.multitest import multipletests

from scipy import stats

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def analyze_perturbseq(expression_matrix, perturbations, gene_names, 
                       control_name='Non-targeting'):
    """
    Analyze single-cell perturbation experiment (Perturb-seq/CROP-seq).
    
    Parameters
    ----------
    expression_matrix : ndarray
        Gene expression matrix (cells × genes)
    perturbations : array-like
        Perturbation assignment for each cell
    gene_names : list
        Gene names
    control_name : str
        Name of control perturbation
    
    Returns
    -------
    results : DataFrame
        Differential expression results for each perturbation
    """
    print("\n" + "="*70)
    print("SINGLE-CELL PERTURBATION ANALYSIS (Perturb-seq)")
    print("="*70)
    
    unique_perts = np.unique(perturbations)
    
    print(f"\n📊 Data Summary:")
    print(f"  Cells: {expression_matrix.shape[0]}")
    print(f"  Genes: {expression_matrix.shape[1]}")
    print(f"  Perturbations: {len(unique_perts)}")
    
    # Get control cells
    control_mask = perturbations == control_name
    control_expr = expression_matrix[control_mask, :]
    
    print(f"  Control cells: {control_expr.shape[0]}")
    
    # Analyze each perturbation vs control
    all_results = []
    
    for pert in unique_perts:
        if pert == control_name:
            continue
        
        pert_mask = perturbations == pert
        pert_expr = expression_matrix[pert_mask, :]
        
        if pert_expr.shape[0] < 10:
            print(f"  ⚠️  Skipping {pert} (only {pert_expr.shape[0]} cells)")
            continue
        
        print(f"\n🔬 Analyzing: {pert} ({pert_expr.shape[0]} cells)")
        
        # For each gene, test differential expression
        for gene_idx, gene in enumerate(gene_names):
            control_gene = control_expr[:, gene_idx]
            pert_gene = pert_expr[:, gene_idx]
            
            # Wilcoxon rank-sum test (non-parametric)
            try:
                stat, p_val = stats.mannwhitneyu(pert_gene, control_gene, alternative='two-sided')
                
                # Calculate fold-change
                mean_control = np.mean(control_gene)
                mean_pert = np.mean(pert_gene)
                
                if mean_control > 0:
                    log2fc = np.log2((mean_pert + 1) / (mean_control + 1))
                else:
                    log2fc = 0
                
                all_results.append({
                    'Perturbation': pert,
                    'Gene': gene,
                    'Mean_Control': mean_control,
                    'Mean_Perturbed': mean_pert,
                    'Log2FC': log2fc,
                    'P_value': p_val
                })
            except:
                pass
    
    results_df = pd.DataFrame(all_results)
    
    # FDR correction per perturbation
    results_with_fdr = []
    for pert in results_df['Perturbation'].unique():
        pert_results = results_df[results_df['Perturbation'] == pert].copy()
        
        reject, pvals_corrected, _, _ = multipletests(
            pert_results['P_value'], alpha=0.05, method='fdr_bh'
        )
        
        pert_results['FDR'] = pvals_corrected
        pert_results['Significant'] = reject
        
        results_with_fdr.append(pert_results)
    
    final_results = pd.concat(results_with_fdr, ignore_index=True)
    
    print(f"\n📈 Summary Across All Perturbations:")
    print(f"  Total tests: {len(final_results)}")
    print(f"  Significant DEGs (FDR < 0.05): {final_results['Significant'].sum()}")
    
    # Summary per perturbation
    summary = final_results[final_results['Significant']].groupby('Perturbation').size()
    print(f"\n🎯 DEGs per Perturbation:")
    print(summary.to_string())
    
    print("\n" + "="*70)
    
    return final_results

def visualize_perturbseq_effects(results, perturbations_to_show=None, top_n=20):
    """
    Visualize perturbation effects with heatmap and volcano plots.
    
    Parameters
    ----------
    results : DataFrame
        Results from analyze_perturbseq
    perturbations_to_show : list
        Specific perturbations to visualize (default: top 3 by DEGs)
    top_n : int
        Number of top DEGs to show in heatmap
    """
    # Select perturbations to visualize
    if perturbations_to_show is None:
        pert_counts = results[results['Significant']].groupby('Perturbation').size()
        perturbations_to_show = pert_counts.nlargest(3).index.tolist()
    
    n_perts = len(perturbations_to_show)
    
    fig, axes = plt.subplots(1, n_perts, figsize=(6*n_perts, 6))
    if n_perts == 1:
        axes = [axes]
    
    for idx, pert in enumerate(perturbations_to_show):
        ax = axes[idx]
        
        pert_data = results[results['Perturbation'] == pert]
        
        # Volcano plot
        non_sig = pert_data[~pert_data['Significant']]
        sig = pert_data[pert_data['Significant']]
        
        ax.scatter(non_sig['Log2FC'], -np.log10(non_sig['FDR']), 
                  alpha=0.3, s=20, c='gray')
        ax.scatter(sig['Log2FC'], -np.log10(sig['FDR']), 
                  alpha=0.7, s=40, c='red', edgecolors='black')
        
        # Thresholds
        ax.axhline(-np.log10(0.05), color='red', linestyle='--', linewidth=1.5)
        ax.axvline(1, color='black', linestyle='--', linewidth=1)
        ax.axvline(-1, color='black', linestyle='--', linewidth=1)
        
        # Annotate top genes
        top_genes = sig.nlargest(5, 'Log2FC')
        for _, row in top_genes.iterrows():
            ax.annotate(row['Gene'], 
                       xy=(row['Log2FC'], -np.log10(row['FDR'])),
                       xytext=(3, 3), textcoords='offset points',
                       fontsize=8, fontweight='bold')
        
        ax.set_xlabel('Log2 Fold-Change', fontweight='bold')
        ax.set_ylabel('-Log10(FDR)', fontweight='bold')
        ax.set_title(f'{pert} Knockout', fontweight='bold', fontsize=12)
        ax.grid(alpha=0.3)
    
    plt.tight_layout()
    plt.show()
    
    # Heatmap of top DEGs
    sig_results = results[results['Significant']]
    
    if len(sig_results) > 0:
        # Get top DEGs per perturbation
        top_degs = []
        for pert in perturbations_to_show:
            pert_degs = sig_results[sig_results['Perturbation'] == pert].nlargest(top_n, 'Log2FC')
            top_degs.append(pert_degs)
        
        combined_degs = pd.concat(top_degs)
        
        # Create heatmap matrix
        heatmap_data = combined_degs.pivot_table(
            index='Gene', columns='Perturbation', values='Log2FC', fill_value=0
        )
        
        # Plot
        plt.figure(figsize=(10, 12))
        sns.heatmap(heatmap_data, cmap='RdBu_r', center=0, 
                   cbar_kws={'label': 'Log2 Fold-Change'},
                   linewidths=0.5, linecolor='lightgray')
        plt.title('Top Differentially Expressed Genes', fontweight='bold', fontsize=14)
        plt.xlabel('Perturbation', fontweight='bold')
        plt.ylabel('Gene', fontweight='bold')
        plt.tight_layout()
        plt.show()

# Example: Simulated Perturb-seq data
print("\n\n=== Example: Perturb-seq Analysis ===")

np.random.seed(789)

# Simulate data
n_cells = 500
n_genes = 100
n_perturbations = 5

gene_names = [f'Gene{i:02d}' for i in range(1, n_genes + 1)]
pert_names = ['Non-targeting'] + [f'KO_{i}' for i in range(1, n_perturbations)]

# Assign perturbations
n_cells_per_pert = n_cells // len(pert_names)
perturbations = np.repeat(pert_names, n_cells_per_pert)

# Base expression
expression = np.random.negative_binomial(n=5, p=0.3, size=(n_cells, n_genes)) / 10.0

# Add perturbation effects
for i, pert in enumerate(pert_names):
    if pert == 'Non-targeting':
        continue
    
    pert_mask = perturbations == pert
    
    # Each knockout affects 10 downstream genes
    target_idx = pert.split('_')[1]
    affected_genes = np.random.choice(n_genes, 10, replace=False)
    
    for gene_idx in affected_genes:
        # Random direction and magnitude
        effect = np.random.choice([-1, 1]) * np.random.uniform(1.5, 3.0)
        expression[pert_mask, gene_idx] *= effect

# Add noise
expression = expression + np.random.normal(0, 0.5, expression.shape)
expression = np.maximum(expression, 0)

# Analyze
perturbseq_results = analyze_perturbseq(expression, perturbations, gene_names)

# Visualize
visualize_perturbseq_effects(perturbseq_results)
