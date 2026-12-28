# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.8 Virtual Screening Application
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from torch_geometric.data import Batch

import torch

import pandas as pd

def virtual_screening(model, compound_smiles_list, target_protein_seq, device, top_k=100):
    """
    Virtual screening: rank compounds by predicted affinity to target.
    
    Args:
        model: Trained model
        compound_smiles_list: List of SMILES strings
        target_protein_seq: Target protein sequence
        top_k: Return top K compounds
    
    Returns:
        DataFrame with top compounds and predicted affinities
    """
    model.eval()
    
    predictions = []
    valid_smiles = []
    
    # Encode protein once (same for all compounds)
    protein_encoded = protein_to_sequence_encoding(target_protein_seq).to(device)
    
    with torch.no_grad():
        for smiles in compound_smiles_list:
            # Convert to graph
            drug_graph = smiles_to_graph(smiles)
            if drug_graph is None:
                continue  # Skip invalid SMILES
            
            drug_batch = Batch.from_data_list([drug_graph]).to(device)
            protein_batch = protein_encoded.unsqueeze(0)
            
            # Predict affinity
            pred_affinity = model(drug_batch, protein_batch).item()
            
            predictions.append(pred_affinity)
            valid_smiles.append(smiles)
    
    # Create results DataFrame
    results = pd.DataFrame({
        'SMILES': valid_smiles,
        'Predicted_pKd': predictions
    })
    
    # Sort by affinity (higher pKd = stronger binding)
    results = results.sort_values('Predicted_pKd', ascending=False)
    
    # Return top K
    return results.head(top_k)

# Example: Screen compounds against EGFR kinase
egfr_sequence = "MENFQKVEKIGEGTYGVVYKARNKLTGEVVALKKIRLDTETEGVPSTAIREISLLKELL"  # Truncated for demo

# Load compound library (for demo, use random SMILES)
# In practice, load from ChEMBL, ZINC, etc.
compound_library = [
    "CC1=C2C=C(C=CC2=NN1)C3=CC(=CN=C3)OCC(CC4=CC=CC=C4)N",
    "C1CC2=C(C=CC(=C2)F)NC1=O",
    "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
    # ... 10,000 more compounds
]

top_hits = virtual_screening(model, compound_library, egfr_sequence, device, top_k=100)

print("Top 10 predicted binders:")
print(top_hits.head(10))
