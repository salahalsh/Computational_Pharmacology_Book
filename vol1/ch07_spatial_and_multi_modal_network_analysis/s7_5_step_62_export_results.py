# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 6: Interpretation & Export (20 minutes) > Step 6.2: Export Results
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import os

import pandas as pd

def export_results(adata, ccc_results, domain_ccc, output_dir='./results'):
    """
    Export analysis results to files.
    """
    print("\n" + "="*60)
    print("EXPORTING RESULTS")
    print("="*60)
    
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    
    print(f"\n📁 Saving results to: {output_dir}/")
    
    # 1. Save processed AnnData object
    adata_file = f"{output_dir}/spatial_analysis.h5ad"
    adata.write(adata_file)
    print(f"  ✓ Saved AnnData: {adata_file}")
    
    # 2. Export spatial domains
    domains_file = f"{output_dir}/spatial_domains.csv"
    domain_df = adata.obs[['spatial_domain']].copy()
    domain_df['spot_id'] = adata.obs_names
    domain_df['x'] = adata.obsm['spatial'][:, 0]
    domain_df['y'] = adata.obsm['spatial'][:, 1]
    domain_df.to_csv(domains_file, index=False)
    print(f"  ✓ Saved domains: {domains_file}")
    
    # 3. Export cell type scores
    scores_file = f"{output_dir}/cell_type_scores.csv"
    score_cols = [col for col in adata.obs.columns if col.endswith('_score')]
    if score_cols:
        scores_df = adata.obs[score_cols].copy()
        scores_df['spot_id'] = adata.obs_names
        scores_df.to_csv(scores_file, index=False)
        print(f"  ✓ Saved cell type scores: {scores_file}")
    
    # 4. Export CCC results
    if len(ccc_results) > 0:
        ccc_file = f"{output_dir}/ccc_interactions.csv"
        ccc_results.to_csv(ccc_file, index=False)
        print(f"  ✓ Saved CCC results: {ccc_file}")
    
    # 5. Export domain-level CCC
    if domain_ccc is not None and len(domain_ccc) > 0:
        domain_ccc_file = f"{output_dir}/domain_ccc.csv"
        domain_ccc.to_csv(domain_ccc_file, index=False)
        print(f"  ✓ Saved domain CCC: {domain_ccc_file}")
    
    # 6. Generate summary report
    report_file = f"{output_dir}/analysis_report.txt"
    with open(report_file, 'w') as f:
        f.write("="*80 + "\n")
        f.write("SPATIAL NETWORK ANALYSIS REPORT\n")
        f.write("="*80 + "\n\n")
        f.write(f"Analysis Date: {pd.Timestamp.now()}\n\n")
        f.write(f"Dataset: {adata.n_obs} spots × {adata.n_vars} genes\n")
        f.write(f"Spatial Domains: {len(adata.obs['spatial_domain'].unique())}\n")
        f.write(f"CCC Interactions: {len(ccc_results)}\n")
    print(f"  ✓ Saved report: {report_file}")
    
    print(f"\n✓ All results exported successfully!")
    print(f"\n📦 Output files:")
    for file in os.listdir(output_dir):
        size = os.path.getsize(f"{output_dir}/{file}")
        print(f"  • {file} ({size/1024:.1f} KB)")
    
    print("\n" + "="*60)

# Export results
export_results(adata, ccc_results, domain_ccc, output_dir='./tutorial_results')
