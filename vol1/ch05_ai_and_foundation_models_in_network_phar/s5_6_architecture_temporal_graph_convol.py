# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.6 Deep Learning for Network Dynamics > 5.6.3 Temporal Graph Neural Networks > Architecture: Temporal Graph Convolutional Network
# Source file: section_5_6_deep_learning_network_dynamics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch

import numpy as np

class TemporalGCN(nn.Module):
    """
    Temporal GCN for evolving biological networks.
    
    Combines GCN for spatial dependencies + RNN for temporal dependencies.
    """
    
    def __init__(self, num_nodes, node_features, hidden_dim=64, num_timesteps=10):
        super().__init__()
        
        self.num_nodes = num_nodes
        self.hidden_dim = hidden_dim
        
        # GCN layers for each time step
        from torch_geometric.nn import GCNConv
        self.gcn1 = GCNConv(node_features, hidden_dim)
        self.gcn2 = GCNConv(hidden_dim, hidden_dim)
        
        # LSTM for temporal evolution
        self.lstm = nn.LSTM(
            input_size=hidden_dim,
            hidden_size=hidden_dim,
            num_layers=2,
            batch_first=True
        )
        
        # Output layer
        self.fc = nn.Linear(hidden_dim, node_features)  # Predict future node features
    
    def forward(self, x_sequence, edge_index_sequence):
        """
        Forward pass through temporal GCN.
        
        Args:
            x_sequence: Node features over time [num_timesteps, num_nodes, node_features]
            edge_index_sequence: Edge indices over time [num_timesteps, 2, num_edges]
        
        Returns:
            Predicted node features at next time step [num_nodes, node_features]
        """
        num_timesteps = x_sequence.shape[0]
        
        # Process each time step with GCN
        temporal_embeddings = []
        
        for t in range(num_timesteps):
            x_t = x_sequence[t]  # [num_nodes, node_features]
            edge_index_t = edge_index_sequence[t]  # [2, num_edges]
            
            # GCN forward
            h = self.gcn1(x_t, edge_index_t)
            h = torch.relu(h)
            h = self.gcn2(h, edge_index_t)
            
            temporal_embeddings.append(h)  # [num_nodes, hidden_dim]
        
        # Stack temporal embeddings
        temporal_embeddings = torch.stack(temporal_embeddings, dim=1)  # [num_nodes, num_timesteps, hidden_dim]
        
        # LSTM for temporal modeling
        lstm_out, (h_n, c_n) = self.lstm(temporal_embeddings)  # [num_nodes, num_timesteps, hidden_dim]
        
        # Use last hidden state to predict next time step
        last_hidden = lstm_out[:, -1, :]  # [num_nodes, hidden_dim]
        predictions = self.fc(last_hidden)  # [num_nodes, node_features]
        
        return predictions

# Example: Predict gene expression in dynamic gene regulatory network
def predict_gene_network_dynamics():
    """
    Model: Gene regulatory network where edges (regulations) and node features
    (gene expression) change over time.
    """
    num_genes = 100
    num_timesteps = 20
    gene_features = 10  # e.g., expression, methylation, accessibility
    
    # Simulate temporal gene regulatory network
    # In practice, load from real data
    x_sequence = torch.randn(num_timesteps, num_genes, gene_features)
    
    # Edge indices change over time (some regulations activate/deactivate)
    edge_index_sequence = []
    for t in range(num_timesteps):
        # Random graph for demonstration
        num_edges = np.random.randint(200, 400)
        edge_index = torch.randint(0, num_genes, (2, num_edges))
        edge_index_sequence.append(edge_index)
    # Keep as a Python list: each timestep has a different edge count, so the
    # tensors cannot be stacked; forward() indexes edge_index_sequence[t] directly.
    
    # Initialize model
    model = TemporalGCN(num_nodes=num_genes, node_features=gene_features, hidden_dim=64)
    
    # Forward pass
    predictions = model(x_sequence, edge_index_sequence)
    
    print(f"Predicted gene features at next time step: {predictions.shape}")
    return predictions

predictions = predict_gene_network_dynamics()
