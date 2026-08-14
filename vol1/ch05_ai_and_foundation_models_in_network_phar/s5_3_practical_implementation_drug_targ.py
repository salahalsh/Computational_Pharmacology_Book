# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.3 Graph Attention Networks (GATs) > Practical Implementation: Drug-Target Interaction Prediction
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from torch_geometric.nn import GATConv, GATv2Conv, global_mean_pool
import torch
import torch.nn as nn
import torch.nn.functional as F

class DrugTargetGAT(nn.Module):
    """
    Drug-Target Interaction model using GAT
    Drug: Molecular graph
    Target: Protein residue graph (or sequence embedding)
    """
    def __init__(self, drug_input_dim=11, target_input_dim=1280, 
                 hidden_dim=128, num_heads=4):
        super(DrugTargetGAT, self).__init__()
        
        # Drug encoder: GAT on molecular graph
        self.drug_gat1 = GATv2Conv(drug_input_dim, hidden_dim, heads=num_heads, concat=True)
        self.drug_gat2 = GATv2Conv(hidden_dim * num_heads, hidden_dim, heads=num_heads, concat=True)
        self.drug_gat3 = GATv2Conv(hidden_dim * num_heads, hidden_dim, heads=1, concat=False)
        
        # Target encoder: could be GAT on residue graph or just MLP on ESM embeddings
        self.target_fc1 = nn.Linear(target_input_dim, hidden_dim * 2)
        self.target_fc2 = nn.Linear(hidden_dim * 2, hidden_dim)
        
        # Interaction predictor: combine drug + target representations
        self.interaction_fc1 = nn.Linear(hidden_dim * 2, hidden_dim)
        self.interaction_fc2 = nn.Linear(hidden_dim, hidden_dim // 2)
        self.interaction_fc3 = nn.Linear(hidden_dim // 2, 1)
        
        self.dropout = nn.Dropout(0.3)
    
    def forward(self, drug_data, target_embedding):
        """
        drug_data: PyTorch Geometric Data object (molecular graph)
        target_embedding: Tensor [batch_size, target_input_dim] (e.g., ESM-2 embedding)
        """
        # Encode drug (molecular graph with GAT)
        x_drug, edge_index, batch = drug_data.x, drug_data.edge_index, drug_data.batch
        
        x_drug = self.drug_gat1(x_drug, edge_index)
        x_drug = F.elu(x_drug)
        x_drug = self.dropout(x_drug)
        
        x_drug = self.drug_gat2(x_drug, edge_index)
        x_drug = F.elu(x_drug)
        x_drug = self.dropout(x_drug)
        
        x_drug = self.drug_gat3(x_drug, edge_index)
        x_drug = F.elu(x_drug)
        
        # Global pooling
        drug_repr = global_mean_pool(x_drug, batch)  # [batch_size, hidden_dim]
        
        # Encode target (protein sequence embedding)
        target_repr = self.target_fc1(target_embedding)
        target_repr = F.relu(target_repr)
        target_repr = self.dropout(target_repr)
        target_repr = self.target_fc2(target_repr)
        target_repr = F.relu(target_repr)  # [batch_size, hidden_dim]
        
        # Concatenate drug + target
        combined = torch.cat([drug_repr, target_repr], dim=1)  # [batch_size, hidden_dim*2]
        
        # Predict binding affinity
        x = self.interaction_fc1(combined)
        x = F.relu(x)
        x = self.dropout(x)
        x = self.interaction_fc2(x)
        x = F.relu(x)
        x = self.interaction_fc3(x)
        
        return x  # Predicted IC50 or binding affinity

# Example training loop
def train_drug_target_gat():
    model = DrugTargetGAT()
    optimizer = torch.optim.Adam(model.parameters(), lr=0.0001)
    criterion = nn.MSELoss()
    
    # Load data (drug graphs + target embeddings + IC50 labels)
    # ... data loading code ...
    
    model.train()
    for epoch in range(200):
        for drug_batch, target_batch, ic50_labels in train_loader:
            optimizer.zero_grad()
            pred = model(drug_batch, target_batch)
            loss = criterion(pred, ic50_labels)
            loss.backward()
            optimizer.step()
        
        if (epoch + 1) % 20 == 0:
            print(f"Epoch {epoch+1}, Loss: {loss.item():.4f}")
    
    return model
