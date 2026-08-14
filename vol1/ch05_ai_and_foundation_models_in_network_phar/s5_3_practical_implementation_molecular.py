# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.2 Graph Convolutional Networks (GCNs) > Practical Implementation: Molecular Property Prediction
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.nn import GCNConv, global_mean_pool
from torch_geometric.data import Data, DataLoader
from rdkit import Chem
from rdkit.Chem import Descriptors
import numpy as np

# Step 1: Convert SMILES to PyTorch Geometric graph
def smiles_to_graph(smiles):
    """Convert SMILES string to graph representation"""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    
    # Node features: atom type (one-hot), degree, hybridization
    atom_features = []
    for atom in mol.GetAtoms():
        # One-hot encoding for common atoms
        atom_type = [0] * 9  # C, N, O, F, P, S, Cl, Br, I
        atom_mapping = {'C': 0, 'N': 1, 'O': 2, 'F': 3, 'P': 4, 'S': 5, 'Cl': 6, 'Br': 7, 'I': 8}
        symbol = atom.GetSymbol()
        if symbol in atom_mapping:
            atom_type[atom_mapping[symbol]] = 1
        
        # Additional features
        degree = atom.GetDegree()
        hybridization = int(atom.GetHybridization())
        
        atom_features.append(atom_type + [degree, hybridization])
    
    x = torch.tensor(atom_features, dtype=torch.float)
    
    # Edge indices: bonds
    edge_indices = []
    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()
        edge_indices.append([i, j])
        edge_indices.append([j, i])  # Undirected graph
    
    edge_index = torch.tensor(edge_indices, dtype=torch.long).t().contiguous()
    
    return Data(x=x, edge_index=edge_index)

# Step 2: Define GCN Model
class MoleculeGCN(nn.Module):
    def __init__(self, input_dim=11, hidden_dim=64, output_dim=1):
        super(MoleculeGCN, self).__init__()
        
        # GCN layers
        self.conv1 = GCNConv(input_dim, hidden_dim)
        self.conv2 = GCNConv(hidden_dim, hidden_dim)
        self.conv3 = GCNConv(hidden_dim, hidden_dim)
        
        # Fully connected layers for prediction
        self.fc1 = nn.Linear(hidden_dim, hidden_dim // 2)
        self.fc2 = nn.Linear(hidden_dim // 2, output_dim)
        
        self.dropout = nn.Dropout(0.2)
    
    def forward(self, data):
        x, edge_index, batch = data.x, data.edge_index, data.batch
        
        # Message passing layers
        x = self.conv1(x, edge_index)
        x = F.relu(x)
        x = self.dropout(x)
        
        x = self.conv2(x, edge_index)
        x = F.relu(x)
        x = self.dropout(x)
        
        x = self.conv3(x, edge_index)
        x = F.relu(x)
        
        # Global pooling: aggregate node features to graph-level
        x = global_mean_pool(x, batch)
        
        # Prediction head
        x = self.fc1(x)
        x = F.relu(x)
        x = self.dropout(x)
        x = self.fc2(x)
        
        return x

# Step 3: Training Loop
def train_gcn():
    # Load dataset (example: lipophilicity from MoleculeNet)
    smiles_list = [
        "CC(C)Cc1ccc(cc1)C(C)C(=O)O",  # Ibuprofen
        "CC(=O)Oc1ccccc1C(=O)O",  # Aspirin
        # ... more molecules ...
    ]
    
    logp_values = [3.5, 1.2]  # Example LogP values
    
    # Convert to graphs
    graph_list = []
    for smiles, logp in zip(smiles_list, logp_values):
        graph = smiles_to_graph(smiles)
        if graph is not None:
            graph.y = torch.tensor([[logp]], dtype=torch.float)
            graph_list.append(graph)
    
    # DataLoader
    loader = DataLoader(graph_list, batch_size=32, shuffle=True)
    
    # Model, optimizer, loss
    model = MoleculeGCN()
    optimizer = torch.optim.Adam(model.parameters(), lr=0.001)
    criterion = nn.MSELoss()
    
    # Training
    model.train()
    for epoch in range(100):
        total_loss = 0
        for batch in loader:
            optimizer.zero_grad()
            pred = model(batch)
            loss = criterion(pred, batch.y)
            loss.backward()
            optimizer.step()
            total_loss += loss.item()
        
        if (epoch + 1) % 10 == 0:
            print(f"Epoch {epoch+1}, Loss: {total_loss/len(loader):.4f}")
    
    return model

# Example usage
# model = train_gcn()
