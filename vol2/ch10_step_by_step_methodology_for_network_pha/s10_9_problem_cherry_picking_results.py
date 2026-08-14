# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.2 Over-Interpretation of Correlations > Problem: Cherry-Picking Results
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def detect_cherry_picking(all_results_df, reported_results_df):
    """
    Check for selective reporting
    """
    total_significant = (all_results_df['p_adjusted'] < 0.05).sum()
    n_reported = len(reported_results_df)
    
    reporting_rate = n_reported / total_significant if total_significant > 0 else 0
    
    print("="*80)
    print("REPORTING COMPLETENESS CHECK")
    print("="*80)
    print(f"Total significant results: {total_significant}")
    print(f"Results reported: {n_reported}")
    print(f"Reporting rate: {reporting_rate:.1%}")
    
    if reporting_rate < 0.5:
        print("\n❌ WARNING: Less than 50% of significant results reported!")
        print("   This may indicate selective reporting (cherry-picking)")
        print("   Recommendation: Report all significant findings or justify selection")
    elif reporting_rate < 0.8:
        print("\n⚠️  CAUTION: Only {:.1%} of significant results reported".format(reporting_rate))
        print("   Consider reporting more comprehensive results")
    else:
        print("\n✅ Good reporting completeness")
    
    # Check if reported results are biased
    if 'p_adjusted' in all_results_df.columns:
        reported_avg_p = reported_results_df['p_adjusted'].mean()
        all_avg_p = all_results_df[all_results_df['p_adjusted'] < 0.05]['p_adjusted'].mean()
        
        if reported_avg_p < all_avg_p * 0.5:
            print(f"\n⚠️  Reported results have much lower p-values ({reported_avg_p:.2e} vs {all_avg_p:.2e})")
            print("   This suggests selective reporting of most significant results")
    
    return reporting_rate

# Example
# all_pathways = 200 significant pathways
# you_reported = 5 pathways that support your hypothesis
rate = detect_cherry_picking(all_pathways_df, reported_pathways_df)
