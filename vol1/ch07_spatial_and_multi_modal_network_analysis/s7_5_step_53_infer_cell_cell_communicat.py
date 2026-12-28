# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 5: Infer Cell-Cell Communication Networks (45 minutes) > Step 5.3: Infer Cell-Cell Communication
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def infer_ccc_simple(adata, lr_database, cell_type_markers, min_expression=0.1):
    """
    Infer cell-cell communication (CCC) between spots.
    
    Communication Strength Formula:
    CCC_strength = Ligand_expr(sender) × Receptor_expr(receiver) × Proximity_weight
    
    This is SIMPLIFIED for tutorial. Real analysis uses:
    - Deconvolved cell type proportions (not scores)
    - Statistical significance testing
    - Permutation tests for null distribution
    """
    print("\n" + "="*60)
    print("CELL-CELL COMMUNICATION INFERENCE")
    print("="*60)
    
    print("\n📌 Inferring L-R interactions...")
    
    # Get expression matrix
    if hasattr(adata.X, 'toarray'):
        expr_matrix = adata.X.toarray()
    else:
        expr_matrix = adata.X.copy()
    
    gene_names = adata.var_names
    proximity = adata.obsp['proximity_weights']
    
    # Store communication results
    ccc_results = []
    
    for pair_name, lr_info in lr_database.iterrows():
        ligand = lr_info['ligand']
        receptor = lr_info['receptor']
        pathway = lr_info['pathway']
        
        # Check if L-R genes exist
        if ligand not in gene_names or receptor not in gene_names:
            continue
        
        ligand_idx = list(gene_names).index(ligand)
        receptor_idx = list(gene_names).index(receptor)
        
        ligand_expr = expr_matrix[:, ligand_idx]
        receptor_expr = expr_matrix[:, receptor_idx]
        
        # Filter low expression
        ligand_expressed = ligand_expr > min_expression
        receptor_expressed = receptor_expr > min_expression
        
        if ligand_expressed.sum() == 0 or receptor_expressed.sum() == 0:
            continue
        
        # Calculate communication strength for all spot pairs
        for sender_idx in range(adata.n_obs):
            if not ligand_expressed[sender_idx]:
                continue
            
            for receiver_idx in range(adata.n_obs):
                if not receptor_expressed[receiver_idx]:
                    continue
                
                if sender_idx == receiver_idx:  # Skip self-communication
                    continue
                
                # Communication strength = L × R × proximity
                strength = (ligand_expr[sender_idx] * 
                           receptor_expr[receiver_idx] * 
                           proximity[sender_idx, receiver_idx])
                
                if strength > 0.01:  # Threshold for significant communication
                    ccc_results.append({
                        'sender_spot': sender_idx,
                        'receiver_spot': receiver_idx,
                        'ligand': ligand,
                        'receptor': receptor,
                        'pair': pair_name,
                        'pathway': pathway,
                        'strength': strength
                    })
    
    ccc_df = pd.DataFrame(ccc_results)
    
    print(f"\n📊 Communication Results:")
    print(f"  Total L-R pairs tested: {len(lr_database)}")
    print(f"  L-R pairs with expression: {ccc_df['pair'].nunique()}")
    print(f"  Total interactions detected: {len(ccc_df)}")
    
    if len(ccc_df) > 0:
        print(f"\n  Top pathways:")
        for pathway, count in ccc_df['pathway'].value_counts().head(5).items():
            print(f"    • {pathway}: {count} interactions")
        
        print(f"\n  Mean communication strength: {ccc_df['strength'].mean():.4f}")
        print(f"  Max communication strength: {ccc_df['strength'].max():.4f}")
    
    print("\n" + "="*60)
    
    return ccc_df

# Infer communication
ccc_results = infer_ccc_simple(adata, lr_database, cell_type_markers, min_expression=0.1)
