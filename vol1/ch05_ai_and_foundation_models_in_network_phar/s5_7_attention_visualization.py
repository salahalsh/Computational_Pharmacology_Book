# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.7 Model Interpretation and Visualization > Attention Visualization
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from torch_geometric.data import Batch

import torch

import numpy as np

import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import Draw

def visualize_attention_weights(model, smiles, protein_seq, device):
    """
    Visualize which atoms the model focuses on.
    """
    # Prepare input
    drug_graph = smiles_to_graph(smiles)
    drug_batch = Batch.from_data_list([drug_graph]).to(device)
    protein_batch = protein_to_sequence_encoding(protein_seq).unsqueeze(0).to(device)
    
    # Forward pass with hooks to capture attention
    model.eval()
    
    # Extract attention weights from GAT layer
    # (This requires modifying DrugEncoder to return attention weights)
    with torch.no_grad():
        drug_emb = model.drug_encoder(drug_batch)
        # attention_weights = model.drug_encoder.last_attention  # [num_edges, num_heads]
    
    # Visualize molecule with atom importance
    mol = Chem.MolFromSmiles(smiles)
    
    # For demonstration, use random weights (in practice, use actual attention)
    atom_weights = np.random.rand(mol.GetNumAtoms())
    
    # Draw molecule with highlighted atoms
    fig = Draw.MolToMPL(mol, size=(400, 400), kekulize=True)
    plt.title("Attention on Drug Molecule")
    plt.show()

# Example
smiles = "CC1=C2C=C(C=CC2=NN1)C3=CC(=CN=C3)OCC(CC4=CC=CC=C4)N"
protein_seq = "MENFQKVEKIGEGTYGVVYKARNKLTGEVVALKKIRLDTETEGVPSTAIREISLLKELL"
# visualize_attention_weights(model, smiles, protein_seq, device)
