# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.4 Niche-Specific Network Construction > Clinical Applications: Spatial Networks in Disease
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def identify_clinical_relevant_networks(comm_network, clinical_data, 
                                       outcome_col='survival_months'):
    """
    Identify spatial network features associated with clinical outcomes.
    
    Parameters
    ----------
    comm_network : DataFrame
        Communication network with 'strength' column
    clinical_data : DataFrame
        Clinical metadata (patient ID, outcomes)
    outcome_col : str
        Column with clinical outcome (survival, response, etc.)
    
    Returns
    -------
    associations : DataFrame
        L-R interactions associated with outcome
    """
    from scipy.stats import spearmanr
    
    # Aggregate communication strength per patient/sample
    # (Requires patient ID mapping to spatial data)
    
    print("\n=== Clinical Association Analysis ===")
    print("Example workflow:")
    print("1. Aggregate L-R strength per patient")
    print("2. Correlate with clinical outcomes (survival, response)")
    print("3. Identify prognostic spatial network signatures")
    print("\nExample associations:")
    print("- High tumor-fibroblast TGFβ signaling → worse survival")
    print("- High T cell-tumor PD1-PDL1 → immune evasion")
    print("- Spatial proximity of immune-tumor cells → better response")
    
    # Simulated example
    example_associations = pd.DataFrame({
        'interaction': ['TGFB1_TGFBR1', 'CD274_PDCD1', 'CXCL12_CXCR4'],
        'sender_receiver': ['Fibroblast→Tumor', 'Tumor→T_cell', 'Stromal→T_cell'],
        'correlation_with_survival': [-0.65, -0.58, 0.42],
        'p_value': [0.001, 0.003, 0.015],
        'clinical_interpretation': [
            'High TGFβ → Poor prognosis (immunosuppression)',
            'High PD-L1 → Immune evasion → Shorter survival',
            'CXCL12-CXCR4 → T cell recruitment → Better outcome'
        ]
    })
    
    print("\n=== Example Clinical Associations ===")
    print(example_associations.to_string(index=False))
    
    return example_associations

print("\n=== Clinical Network Analysis ===")
print("Usage: associations = identify_clinical_relevant_networks(comm_network, clinical_data)")
