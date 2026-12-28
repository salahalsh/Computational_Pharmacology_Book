# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.2 Step 6: Pathway Enrichment Analysis > 6.4 Reactome Pathway Analysis
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

import requests

def reactome_enrichment(gene_list, species='HSA'):
    """
    Perform Reactome pathway enrichment
    
    Parameters:
    -----------
    gene_list : list
        List of gene symbols
    species : str
        'HSA' = Homo sapiens
        
    Returns:
    --------
    pandas.DataFrame : Enrichment results
    """
    url = "https://reactome.org/AnalysisService/identifiers/?pageSize=1&page=1"
    
    # Prepare data
    data = '\n'.join(gene_list)
    
    headers = {
        'Content-Type': 'text/plain'
    }
    
    response = requests.post(url, data=data, headers=headers)
    
    if response.status_code == 200:
        result = response.json()
        
        # Extract pathway results
        pathways = []
        if 'pathways' in result:
            for pathway in result['pathways']:
                pathways.append({
                    'pathway_id': pathway['stId'],
                    'pathway_name': pathway['name'],
                    'entities_found': pathway['entities']['found'],
                    'entities_total': pathway['entities']['total'],
                    'p_value': pathway['entities']['pValue'],
                    'fdr': pathway['entities']['fdr']
                })
        
        df = pd.DataFrame(pathways)
        df = df.sort_values('fdr')
        
        return df
    else:
        print(f"Error: {response.status_code}")
        return None

# Example usage:
hub_genes = ['PRKAA1', 'INSR', 'IRS1', 'PIK3CA', 'AKT1', 
             'MTOR', 'PPARG', 'TNF', 'IL6', 'NFKB1']

reactome_results = reactome_enrichment(hub_genes)

if reactome_results is not None:
    print("\n🔬 Reactome Pathway Enrichment (FDR < 0.05):")
    significant = reactome_results[reactome_results['fdr'] < 0.05]
    print(significant[['pathway_name', 'entities_found', 'entities_total', 'fdr']])
