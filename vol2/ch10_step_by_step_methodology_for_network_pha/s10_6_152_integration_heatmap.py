# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.2 Step 15: Integration of Computational and Experimental Data > 15.2 Integration Heatmap
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import matplotlib.pyplot as plt

def create_integration_heatmap(data_dict, targets=None):
    """
    Create heatmap integrating multiple data types
    
    Parameters:
    -----------
    data_dict : dict
        Dictionary with format:
        {
            'Data Type 1': {target1: value1, target2: value2, ...},
            'Data Type 2': {target1: value1, target2: value2, ...},
            ...
        }
    targets : list
        Optional list to order targets
        
    Returns:
    --------
    pandas.DataFrame : Integrated data matrix
    """
    import seaborn as sns
    
    # Convert to DataFrame
    df = pd.DataFrame(data_dict)
    
    if targets:
        df = df.reindex(targets)
    
    # Normalize each column (0-1 scale) for visualization
    df_norm = df.copy()
    for col in df_norm.columns:
        min_val = df_norm[col].min()
        max_val = df_norm[col].max()
        if max_val > min_val:
            df_norm[col] = (df_norm[col] - min_val) / (max_val - min_val)
    
    # Create heatmap
    fig, ax = plt.subplots(figsize=(10, 8))
    
    sns.heatmap(df_norm.T, annot=df.T, fmt='.2f', 
                cmap='RdYlBu_r', center=0.5,
                cbar_kws={'label': 'Normalized Score'},
                linewidths=0.5, linecolor='gray',
                ax=ax)
    
    ax.set_xlabel('Targets/Genes', fontsize=12, fontweight='bold')
    ax.set_ylabel('Data Types', fontsize=12, fontweight='bold')
    ax.set_title('Integrated Computational-Experimental Data', 
                 fontsize=14, fontweight='bold')
    
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    
    plt.tight_layout()
    plt.savefig('integration_heatmap.png', dpi=300, bbox_inches='tight')
    
    print(f"✅ Integration Heatmap Created:")
    print(f"   - Targets: {len(df)}")
    print(f"   - Data types: {len(df.columns)}")
    
    return df, fig

# Example:
# integrated_data = {
#     'Network Degree': {'AMPK': 15, 'INSR': 12, 'IRS1': 10, 'PI3K': 14, 'AKT1': 13},
#     'Docking Score': {'AMPK': -8.5, 'INSR': -7.2, 'IRS1': -6.8, 'PI3K': -7.9, 'AKT1': -7.5},
#     'Western Blot FC': {'AMPK': 2.5, 'INSR': 1.8, 'IRS1': 1.4, 'PI3K': 2.2, 'AKT1': 2.0},
#     'qPCR FC': {'AMPK': 2.1, 'INSR': 1.5, 'IRS1': 1.2, 'PI3K': 1.9, 'AKT1': 1.7},
#     'In Vivo FC': {'AMPK': 1.9, 'INSR': 1.4, 'IRS1': 1.1, 'PI3K': 1.7, 'AKT1': 1.5}
# }
# 
# df, fig = create_integration_heatmap(integrated_data)
