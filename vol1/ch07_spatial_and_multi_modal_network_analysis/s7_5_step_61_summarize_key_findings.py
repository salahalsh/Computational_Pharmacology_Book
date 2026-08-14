# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 6: Interpretation & Export (20 minutes) > Step 6.1: Summarize Key Findings
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def summarize_analysis(adata, ccc_results, domain_ccc):
    """
    Generate summary report of spatial network analysis.
    """
    print("\n" + "="*80)
    print(" " * 20 + "ANALYSIS SUMMARY REPORT")
    print("="*80)
    
    print("\n📊 DATASET OVERVIEW")
    print(f"  • Total spots analyzed: {adata.n_obs}")
    print(f"  • Total genes: {adata.n_vars}")
    print(f"  • Highly variable genes: {adata.var['highly_variable'].sum()}")
    
    print("\n🗺️  SPATIAL ORGANIZATION")
    n_domains = len(adata.obs['spatial_domain'].unique())
    print(f"  • Spatial domains identified: {n_domains}")
    for domain in sorted(adata.obs['spatial_domain'].unique()):
        count = (adata.obs['spatial_domain'] == domain).sum()
        print(f"    - Domain {domain}: {count} spots ({count/adata.n_obs*100:.1f}%)")
    
    print("\n💬 CELL-CELL COMMUNICATION")
    if len(ccc_results) > 0:
        print(f"  • Total interactions detected: {len(ccc_results):,}")
        print(f"  • Unique L-R pairs active: {ccc_results['pair'].nunique()}")
        print(f"  • Mean communication strength: {ccc_results['strength'].mean():.4f}")
        
        print(f"\n  • Top 5 active L-R pairs:")
        top_pairs = ccc_results.groupby('pair')['strength'].sum().nlargest(5)
        for idx, (pair, strength) in enumerate(top_pairs.items(), 1):
            print(f"    {idx}. {pair}: {strength:.2f}")
    else:
        print(f"  • No significant interactions detected")
    
    if domain_ccc is not None and len(domain_ccc) > 0:
        print(f"\n  • Domain-level interactions: {len(domain_ccc)}")
        print(f"  • Top domain communication:")
        top_domain = domain_ccc.iloc[0]
        print(f"    → Domain {top_domain['sender_domain']} → Domain {top_domain['receiver_domain']}")
        print(f"    → Pathway: {top_domain['pathway']}, Strength: {top_domain['strength']:.2f}")
    
    print("\n🔬 BIOLOGICAL INSIGHTS")
    print("  Key observations:")
    print("  1. Spatial domains reflect tissue architecture")
    print("  2. Communication networks reveal cell-cell crosstalk")
    print("  3. Pathway analysis highlights signaling mechanisms")
    
    print("\n📝 NEXT STEPS")
    print("  • Validate findings with known biology")
    print("  • Compare with published literature")
    print("  • Plan experimental validation (IHC, IF)")
    print("  • Integrate with other omics data")
    
    print("\n" + "="*80)

# Generate summary
summarize_analysis(adata, ccc_results, domain_ccc)
