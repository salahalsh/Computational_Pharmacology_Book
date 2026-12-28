# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.5 Experimental Validation > 10.5.1 Step 11: In Vitro Validation > 11.3 Pathway Validation
# Source file: chapter_10_section_5_experimental_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def analyze_qpcr(ct_data_file, housekeeping='GAPDH'):
    """
    Analyze qRT-PCR data using ΔΔCt method
    
    Parameters:
    -----------
    ct_data_file : str
        CSV with columns: Gene, Treatment, Replicate, Ct
    housekeeping : str
        Housekeeping gene for normalization
        
    Returns:
    --------
    pandas.DataFrame : Fold changes with statistics
    """
    import pandas as pd
    from scipy import stats
    
    # Load data
    df = pd.read_csv(ct_data_file)
    
    # Calculate ΔCt for each sample
    results = []
    
    for treatment in df['Treatment'].unique():
        treatment_data = df[df['Treatment'] == treatment]
        
        for gene in df['Gene'].unique():
            if gene == housekeeping:
                continue
            
            gene_data = treatment_data[treatment_data['Gene'] == gene]
            hk_data = treatment_data[treatment_data['Gene'] == housekeeping]
            
            # Match replicates
            delta_cts = []
            for rep in gene_data['Replicate'].unique():
                gene_ct = gene_data[gene_data['Replicate'] == rep]['Ct'].values[0]
                hk_ct = hk_data[hk_data['Replicate'] == rep]['Ct'].values[0]
                delta_ct = gene_ct - hk_ct
                delta_cts.append(delta_ct)
            
            results.append({
                'Gene': gene,
                'Treatment': treatment,
                'Delta_Ct_Mean': np.mean(delta_cts),
                'Delta_Ct_SEM': stats.sem(delta_cts)
            })
    
    results_df = pd.DataFrame(results)
    
    # Calculate ΔΔCt and fold change
    final_results = []
    
    for gene in results_df['Gene'].unique():
        gene_data = results_df[results_df['Gene'] == gene]
        
        control_delta_ct = gene_data[gene_data['Treatment'] == 'Control']['Delta_Ct_Mean'].values[0]
        
        for _, row in gene_data.iterrows():
            if row['Treatment'] == 'Control':
                fold_change = 1.0
                p_value = 1.0
            else:
                delta_delta_ct = row['Delta_Ct_Mean'] - control_delta_ct
                fold_change = 2 ** (-delta_delta_ct)
                
                # Placeholder for p-value
                # In practice, calculate from biological replicates
                p_value = 0.05 if abs(delta_delta_ct) > 1 else 0.1
            
            final_results.append({
                'Gene': gene,
                'Treatment': row['Treatment'],
                'Fold_Change': fold_change,
                'Delta_Ct': row['Delta_Ct_Mean'],
                'SEM': row['Delta_Ct_SEM'],
                'p_value': p_value
            })
    
    final_df = pd.DataFrame(final_results)
    
    print("✅ qRT-PCR Analysis:")
    for _, row in final_df[final_df['Treatment'] != 'Control'].iterrows():
        direction = "↑" if row['Fold_Change'] > 1 else "↓"
        print(f"   {row['Gene']}: {row['Fold_Change']:.2f}× {direction}")
    
    return final_df
