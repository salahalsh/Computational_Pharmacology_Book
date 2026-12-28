# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.2 Step 6: Pathway Enrichment Analysis > 6.5 Integrating Enrichment Results
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def create_enrichment_summary(go_results, kegg_results, reactome_results, fdr_threshold=0.05):
    """
    Integrate enrichment results from multiple sources
    
    Parameters:
    -----------
    go_results, kegg_results, reactome_results : pd.DataFrame
        Enrichment results from g:Profiler, Enrichr, Reactome
    fdr_threshold : float
        FDR cutoff for significance (default 0.05)
        
    Returns:
    --------
    dict : Summary of enriched pathways/processes
    """
    summary = {
        'biological_processes': [],
        'molecular_functions': [],
        'pathways': []
    }
    
    # GO Biological Processes
    if go_results is not None:
        go_bp = go_results[(go_results['source'] == 'GO:BP') & 
                           (go_results['fdr'] < fdr_threshold)]
        summary['biological_processes'] = go_bp['term_name'].tolist()
    
    # GO Molecular Functions
    if go_results is not None:
        go_mf = go_results[(go_results['source'] == 'GO:MF') & 
                           (go_results['fdr'] < fdr_threshold)]
        summary['molecular_functions'] = go_mf['term_name'].tolist()
    
    # KEGG Pathways
    if kegg_results is not None:
        kegg_sig = kegg_results[kegg_results['adj_p_value'] < fdr_threshold]
        summary['pathways'].extend(kegg_sig['pathway'].tolist())
    
    # Reactome Pathways
    if reactome_results is not None:
        reactome_sig = reactome_results[reactome_results['fdr'] < fdr_threshold]
        summary['pathways'].extend(reactome_sig['pathway_name'].tolist())
    
    # Remove duplicates
    summary['pathways'] = list(set(summary['pathways']))
    
    return summary

# Example usage:
enrichment_summary = create_enrichment_summary(
    go_enrichment_results, 
    kegg_results, 
    reactome_results,
    fdr_threshold=0.05
)

print("\n📋 Comprehensive Enrichment Summary:")
print("\n🧬 Biological Processes:")
for process in enrichment_summary['biological_processes'][:5]:
    print(f"  - {process}")

print("\n⚙️ Molecular Functions:")
for function in enrichment_summary['molecular_functions'][:5]:
    print(f"  - {function}")

print("\n🗺️ Pathways (KEGG + Reactome):")
for pathway in enrichment_summary['pathways'][:5]:
    print(f"  - {pathway}")

# This summary = biological story for your drug's mechanism of action!
