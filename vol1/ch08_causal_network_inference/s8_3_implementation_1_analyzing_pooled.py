# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.3 Interventional Data Integration > 8.3.2 Python Implementation: CRISPR Screen Analysis > Implementation 1: Analyzing Pooled CRISPR Screen Data
# Source file: section_8_3_interventional_data_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
import warnings
warnings.filterwarnings('ignore')

def analyze_crispr_screen(control_counts, treated_counts, gene_names, 
                          sgRNA_per_gene=4, alpha=0.05):
    """
    Analyze pooled CRISPR screen data to identify causal genes.
    
    Parameters
    ----------
    control_counts : array-like
        sgRNA read counts in control population
    treated_counts : array-like
        sgRNA read counts in treated/selected population
    gene_names : list
        Gene names for each sgRNA
    sgRNA_per_gene : int
        Number of sgRNAs per gene
    alpha : float
        FDR threshold
    
    Returns
    -------
    results : DataFrame
        Gene-level statistics with hits
    """
    print("\n" + "="*70)
    print("POOLED CRISPR SCREEN ANALYSIS")
    print("="*70)
    
    # Normalize counts (CPM)
    control_cpm = (control_counts / control_counts.sum()) * 1e6
    treated_cpm = (treated_counts / treated_counts.sum()) * 1e6
    
    # Add pseudocount to avoid log(0)
    control_cpm = control_cpm + 1
    treated_cpm = treated_cpm + 1
    
    # Calculate log2 fold-change
    log2fc = np.log2(treated_cpm / control_cpm)
    
    # Create sgRNA-level DataFrame
    sgRNA_df = pd.DataFrame({
        'Gene': gene_names,
        'Control_CPM': control_cpm,
        'Treated_CPM': treated_cpm,
        'Log2FC': log2fc
    })
    
    print(f"\n📊 Data Summary:")
    print(f"  Total sgRNAs: {len(sgRNA_df)}")
    print(f"  Unique genes: {sgRNA_df['Gene'].nunique()}")
    print(f"  sgRNAs per gene: {sgRNA_per_gene}")
    
    # Gene-level aggregation (median of sgRNAs)
    gene_df = sgRNA_df.groupby('Gene').agg({
        'Log2FC': ['median', 'mean', 'std', 'count']
    }).reset_index()
    
    gene_df.columns = ['Gene', 'Median_Log2FC', 'Mean_Log2FC', 'Std_Log2FC', 'N_sgRNAs']
    
    # Robust Rank Aggregation (RRA) - simplified version
    # For each gene, test if sgRNAs are enriched in one direction
    p_values = []
    for gene in gene_df['Gene']:
        gene_sgRNAs = sgRNA_df[sgRNA_df['Gene'] == gene]['Log2FC'].values
        # One-sample t-test: are log2FC significantly different from 0?
        if len(gene_sgRNAs) >= 2:
            t_stat, p_val = stats.ttest_1samp(gene_sgRNAs, 0)
            p_values.append(p_val)
        else:
            p_values.append(1.0)
    
    gene_df['P_value'] = p_values
    
    # Multiple testing correction (FDR)
    reject, pvals_corrected, _, _ = multipletests(
        gene_df['P_value'], alpha=alpha, method='fdr_bh'
    )
    
    gene_df['FDR'] = pvals_corrected
    gene_df['Significant'] = reject
    
    # Classify hits
    gene_df['Hit_Type'] = 'Non-hit'
    gene_df.loc[(gene_df['Significant']) & (gene_df['Median_Log2FC'] > 1), 'Hit_Type'] = 'Positive'
    gene_df.loc[(gene_df['Significant']) & (gene_df['Median_Log2FC'] < -1), 'Hit_Type'] = 'Negative'
    
    # Sort by significance
    gene_df = gene_df.sort_values('FDR')
    
    print(f"\n📈 Results:")
    print(f"  Positive hits (enriched): {(gene_df['Hit_Type'] == 'Positive').sum()}")
    print(f"  Negative hits (depleted): {(gene_df['Hit_Type'] == 'Negative').sum()}")
    print(f"  Non-hits: {(gene_df['Hit_Type'] == 'Non-hit').sum()}")
    
    print(f"\n🎯 Top 10 Hits:")
    print(gene_df[gene_df['Significant']].head(10)[
        ['Gene', 'Median_Log2FC', 'FDR', 'Hit_Type']
    ].to_string(index=False))
    
    print("\n" + "="*70)
    
    return gene_df

def visualize_crispr_screen(results, title='CRISPR Screen Results'):
    """
    Visualize CRISPR screen results with volcano plot and rank plot.
    
    Parameters
    ----------
    results : DataFrame
        Gene-level results from analyze_crispr_screen
    title : str
        Plot title
    """
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    
    # Volcano plot
    ax = axes[0]
    
    # Separate by hit type
    non_hits = results[results['Hit_Type'] == 'Non-hit']
    positive = results[results['Hit_Type'] == 'Positive']
    negative = results[results['Hit_Type'] == 'Negative']
    
    # Plot
    ax.scatter(non_hits['Median_Log2FC'], -np.log10(non_hits['FDR']), 
              alpha=0.3, s=30, c='gray', label='Non-hit')
    ax.scatter(positive['Median_Log2FC'], -np.log10(positive['FDR']), 
              alpha=0.7, s=50, c='red', label='Positive hit', edgecolors='black')
    ax.scatter(negative['Median_Log2FC'], -np.log10(negative['FDR']), 
              alpha=0.7, s=50, c='blue', label='Negative hit', edgecolors='black')
    
    # Thresholds
    ax.axhline(-np.log10(0.05), color='red', linestyle='--', linewidth=1.5, 
              label='FDR = 0.05')
    ax.axvline(1, color='black', linestyle='--', linewidth=1)
    ax.axvline(-1, color='black', linestyle='--', linewidth=1)
    
    # Annotate top hits
    top_hits = results[results['Significant']].head(5)
    for _, row in top_hits.iterrows():
        ax.annotate(row['Gene'], 
                   xy=(row['Median_Log2FC'], -np.log10(row['FDR'])),
                   xytext=(5, 5), textcoords='offset points',
                   fontsize=9, fontweight='bold',
                   bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.7))
    
    ax.set_xlabel('Log2 Fold-Change (Treated/Control)', fontweight='bold', fontsize=12)
    ax.set_ylabel('-Log10(FDR)', fontweight='bold', fontsize=12)
    ax.set_title(f'{title} - Volcano Plot', fontweight='bold', fontsize=14)
    ax.legend()
    ax.grid(alpha=0.3)
    
    # Rank plot
    ax = axes[1]
    
    results_sorted = results.sort_values('Median_Log2FC', ascending=False).reset_index(drop=True)
    results_sorted['Rank'] = results_sorted.index + 1
    
    colors = results_sorted['Hit_Type'].map({
        'Positive': 'red',
        'Negative': 'blue',
        'Non-hit': 'gray'
    })
    
    ax.scatter(results_sorted['Rank'], results_sorted['Median_Log2FC'], 
              c=colors, alpha=0.6, s=30)
    ax.axhline(0, color='black', linestyle='-', linewidth=1.5)
    ax.axhline(1, color='red', linestyle='--', linewidth=1)
    ax.axhline(-1, color='blue', linestyle='--', linewidth=1)
    
    ax.set_xlabel('Gene Rank', fontweight='bold', fontsize=12)
    ax.set_ylabel('Log2 Fold-Change', fontweight='bold', fontsize=12)
    ax.set_title(f'{title} - Rank Plot', fontweight='bold', fontsize=14)
    ax.grid(alpha=0.3)
    
    plt.tight_layout()
    plt.show()

# Example: Simulated CRISPR screen
print("\n=== Example: Pooled CRISPR Screen Analysis ===")

np.random.seed(42)
n_genes = 200
sgRNA_per_gene = 4
n_sgRNAs = n_genes * sgRNA_per_gene

# Generate gene names
gene_names = np.repeat([f'Gene{i:03d}' for i in range(1, n_genes + 1)], sgRNA_per_gene)

# Simulate read counts
# Control: uniform distribution
control_counts = np.random.negative_binomial(n=5, p=0.5, size=n_sgRNAs) + 10

# Treated: most genes unchanged, some enriched (positive selection), some depleted
treated_counts = control_counts.copy()

# Positive hits (10 genes): 4-fold enrichment
positive_genes = np.random.choice(n_genes, 10, replace=False)
for gene_idx in positive_genes:
    sgRNA_idx = np.arange(gene_idx * sgRNA_per_gene, (gene_idx + 1) * sgRNA_per_gene)
    treated_counts[sgRNA_idx] = treated_counts[sgRNA_idx] * 4 * np.random.uniform(0.8, 1.2, sgRNA_per_gene)

# Negative hits (15 genes): 4-fold depletion
negative_genes = np.random.choice([i for i in range(n_genes) if i not in positive_genes], 
                                 15, replace=False)
for gene_idx in negative_genes:
    sgRNA_idx = np.arange(gene_idx * sgRNA_per_gene, (gene_idx + 1) * sgRNA_per_gene)
    treated_counts[sgRNA_idx] = treated_counts[sgRNA_idx] * 0.25 * np.random.uniform(0.8, 1.2, sgRNA_per_gene)

# Add noise
treated_counts = treated_counts + np.random.normal(0, 5, n_sgRNAs)
treated_counts = np.maximum(treated_counts, 1)  # No negative counts

# Analyze
results = analyze_crispr_screen(control_counts, treated_counts, gene_names)

# Visualize
visualize_crispr_screen(results, title='Drug Resistance Screen')
