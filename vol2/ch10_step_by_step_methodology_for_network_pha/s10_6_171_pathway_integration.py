# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.4 Step 17: Mechanism of Action Elucidation > 17.1 Pathway Integration
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

def construct_moa_pathway(hub_genes, pathway_enrichment, experimental_validation):
    """
    Construct MOA pathway from hub genes and enriched pathways
    
    Parameters:
    -----------
    hub_genes : list
        List of validated hub genes
    pathway_enrichment : pandas.DataFrame
        Enrichment results with pathways
    experimental_validation : dict
        Experimental evidence for each gene/pathway
        
    Returns:
    --------
    dict : MOA structure
    """
    moa = {
        'primary_targets': [],
        'secondary_effects': [],
        'pathways_modulated': [],
        'biological_outcomes': []
    }
    
    # Classify targets based on experimental evidence
    for gene in hub_genes:
        evidence = experimental_validation.get(gene, {})
        
        if evidence.get('direct_binding', False):
            moa['primary_targets'].append({
                'gene': gene,
                'evidence': 'Direct binding (CETSA/DARTS)',
                'strength': evidence.get('binding_strength', 'unknown')
            })
        elif evidence.get('expression_change', False):
            moa['secondary_effects'].append({
                'gene': gene,
                'evidence': 'Expression/phosphorylation change',
                'fold_change': evidence.get('fold_change', 0)
            })
    
    # Add enriched pathways
    significant_pathways = pathway_enrichment[pathway_enrichment['significant'] == True]
    
    for _, row in significant_pathways.iterrows():
        moa['pathways_modulated'].append({
            'pathway': row['pathway'],
            'p_value': row['p_adjusted'],
            'genes_affected': row['overlap_genes']
        })
    
    print(f"✅ Mechanism of Action Summary:")
    print(f"   - Primary targets: {len(moa['primary_targets'])}")
    print(f"   - Secondary effects: {len(moa['secondary_effects'])}")
    print(f"   - Pathways modulated: {len(moa['pathways_modulated'])}")
    
    return moa

def visualize_moa(moa):
    """
    Create MOA diagram
    """
    import matplotlib.patches as mpatches
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    
    fig, ax = plt.subplots(figsize=(12, 8))
    
    # Define positions for different levels
    y_compound = 0.9
    y_primary = 0.7
    y_pathways = 0.5
    y_outcome = 0.2
    
    # Compound
    compound_box = FancyBboxPatch((0.4, y_compound-0.05), 0.2, 0.1,
                                  boxstyle="round,pad=0.01", 
                                  edgecolor='black', facecolor='lightblue',
                                  linewidth=2)
    ax.add_patch(compound_box)
    ax.text(0.5, y_compound, 'Compound', ha='center', va='center',
            fontsize=12, fontweight='bold')
    
    # Primary targets
    n_primary = len(moa['primary_targets'])
    x_positions = np.linspace(0.2, 0.8, n_primary)
    
    for i, target in enumerate(moa['primary_targets']):
        target_box = FancyBboxPatch((x_positions[i]-0.05, y_primary-0.03), 0.1, 0.06,
                                   boxstyle="round,pad=0.005",
                                   edgecolor='darkgreen', facecolor='lightgreen',
                                   linewidth=1.5)
        ax.add_patch(target_box)
        ax.text(x_positions[i], y_primary, target['gene'], ha='center', va='center',
                fontsize=10, fontweight='bold')
        
        # Arrow from compound
        arrow = FancyArrowPatch((0.5, y_compound-0.05), (x_positions[i], y_primary+0.03),
                               arrowstyle='->', mutation_scale=20, linewidth=2,
                               color='darkgreen')
        ax.add_patch(arrow)
    
    # Pathways
    n_pathways = min(len(moa['pathways_modulated']), 5)  # Show top 5
    x_positions_path = np.linspace(0.1, 0.9, n_pathways)
    
    for i in range(n_pathways):
        pathway = moa['pathways_modulated'][i]
        pathway_box = FancyBboxPatch((x_positions_path[i]-0.08, y_pathways-0.03), 0.16, 0.06,
                                    boxstyle="round,pad=0.005",
                                    edgecolor='darkblue', facecolor='lightcyan',
                                    linewidth=1.5)
        ax.add_patch(pathway_box)
        
        # Wrap pathway name
        pathway_name = pathway['pathway']
        if len(pathway_name) > 20:
            pathway_name = pathway_name[:17] + '...'
        
        ax.text(x_positions_path[i], y_pathways, pathway_name, ha='center', va='center',
                fontsize=8)
    
    # Biological outcome
    outcome_box = FancyBboxPatch((0.3, y_outcome-0.05), 0.4, 0.1,
                                boxstyle="round,pad=0.01",
                                edgecolor='darkred', facecolor='mistyrose',
                                linewidth=2)
    ax.add_patch(outcome_box)
    ax.text(0.5, y_outcome, 'Biological Outcome\n(e.g., Improved Glucose Metabolism)',
            ha='center', va='center', fontsize=11, fontweight='bold')
    
    # Arrows to outcome
    for x in x_positions_path:
        arrow = FancyArrowPatch((x, y_pathways-0.03), (0.5, y_outcome+0.05),
                               arrowstyle='->', mutation_scale=15, linewidth=1.5,
                               color='darkred', alpha=0.5)
        ax.add_patch(arrow)
    
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis('off')
    ax.set_title('Mechanism of Action Diagram', fontsize=16, fontweight='bold', pad=20)
    
    plt.tight_layout()
    plt.savefig('mechanism_of_action_diagram.png', dpi=300, bbox_inches='tight')
    
    return fig

# Example:
# hub_genes_validated = ['AMPK', 'INSR', 'IRS1']
# 
# experimental_evidence = {
#     'AMPK': {'direct_binding': True, 'binding_strength': 'strong', 'fold_change': 2.5},
#     'INSR': {'direct_binding': False, 'expression_change': True, 'fold_change': 1.8},
#     'IRS1': {'direct_binding': False, 'expression_change': True, 'fold_change': 1.5}
# }
# 
# moa = construct_moa_pathway(hub_genes_validated, enrichment_results, experimental_evidence)
# fig = visualize_moa(moa)
