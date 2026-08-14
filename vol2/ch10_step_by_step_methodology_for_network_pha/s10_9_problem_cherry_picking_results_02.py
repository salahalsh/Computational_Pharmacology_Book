# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.2 Over-Interpretation of Correlations > Problem: Cherry-Picking Results
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def create_supplementary_tables(all_results_df, output_prefix='supplementary'):
    """
    Create complete supplementary tables to prevent cherry-picking
    """
    # Table S1: All significant results
    significant = all_results_df[all_results_df['p_adjusted'] < 0.05].sort_values('p_adjusted')
    significant.to_excel(f'{output_prefix}_table_S1_all_significant.xlsx', index=False)
    print(f"✅ Created {output_prefix}_table_S1_all_significant.xlsx")
    print(f"   Contains ALL {len(significant)} significant results")
    
    # Table S2: All tested
    all_results_df.to_excel(f'{output_prefix}_table_S2_all_tested.xlsx', index=False)
    print(f"✅ Created {output_prefix}_table_S2_all_tested.xlsx")
    print(f"   Contains ALL {len(all_results_df)} tested items")
    
    # Summary
    print(f"\n📊 Summary:")
    print(f"   Total tested: {len(all_results_df)}")
    print(f"   Significant (FDR < 0.05): {len(significant)}")
    print(f"   Significance rate: {len(significant)/len(all_results_df)*100:.1f}%")
    
    return significant

significant_df = create_supplementary_tables(pathway_enrichment_results)
