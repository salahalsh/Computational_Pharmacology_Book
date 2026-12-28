# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.10 Deployment and Production Considerations > Model Export for Inference
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Save complete model for deployment
from torch_geometric.data import Batch

import torch

def save_model_for_deployment(model, save_path):
    """Save model with all necessary components"""
    checkpoint = {
        'model_state_dict': model.state_dict(),
        'model_config': {
            'drug_node_dim': 20,
            'drug_edge_dim': 6
        }
    }
    torch.save(checkpoint, save_path)

# Load model for inference
def load_model_for_inference(checkpoint_path, device):
    """Load model for production inference"""
    checkpoint = torch.load(checkpoint_path, map_location=device)
    
    model = DrugProteinInteractionPredictor(
        drug_node_dim=checkpoint['model_config']['drug_node_dim'],
        drug_edge_dim=checkpoint['model_config']['drug_edge_dim']
    )
    model.load_state_dict(checkpoint['model_state_dict'])
    model = model.to(device)
    model.eval()
    
    return model

# Inference API
def predict_affinity(model, smiles, protein_seq, device):
    """
    Single prediction for API endpoint.
    
    Args:
        model: Trained model
        smiles: Drug SMILES string
        protein_seq: Protein amino acid sequence
        device: CPU or GPU
    
    Returns:
        Predicted affinity (pKd)
    """
    model.eval()
    
    with torch.no_grad():
        # Prepare input
        drug_graph = smiles_to_graph(smiles)
        if drug_graph is None:
            return None  # Invalid SMILES
        
        drug_batch = Batch.from_data_list([drug_graph]).to(device)
        protein_batch = protein_to_sequence_encoding(protein_seq).unsqueeze(0).to(device)
        
        # Predict
        affinity = model(drug_batch, protein_batch).item()
    
    return affinity

# Example deployment
save_model_for_deployment(model, 'production_model.pt')
deployed_model = load_model_for_inference('production_model.pt', device)

# Make prediction
test_smiles = "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"
test_protein = "MENFQKVEKIGEGTYGVVYKARNKLTGEVVALKKIRLDTETEGVPSTAIREISLLKELL"
predicted_affinity = predict_affinity(deployed_model, test_smiles, test_protein, device)
print(f"Predicted affinity: {predicted_affinity:.2f} pKd")
