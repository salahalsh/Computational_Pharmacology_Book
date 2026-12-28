# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.4 Message Passing Neural Networks (MPNNs) > Edge Features and Bond Types
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch

from torch_geometric.nn import MessagePassing, global_mean_pool
from torch_geometric.utils import add_self_loops, degree

class MPNNLayer(MessagePassing):
    """Custom MPNN layer with edge features"""
    def __init__(self, node_dim, edge_dim, hidden_dim):
        super(MPNNLayer, self).__init__(aggr='add')  # Aggregation: sum
        
        # Message function: MLP(h_u, h_v, e_uv)
        self.message_mlp = nn.Sequential(
            nn.Linear(node_dim * 2 + edge_dim, hidden_dim),
            nn.ReLU(),
            nn.Linear(hidden_dim, hidden_dim)
        )
        
        # Update function: GRU(h_v, m_v)
        self.gru = nn.GRUCell(hidden_dim, node_dim)
    
    def forward(self, x, edge_index, edge_attr):
        """
        x: Node features [num_nodes, node_dim]
        edge_index: Edge indices [2, num_edges]
        edge_attr: Edge features [num_edges, edge_dim]
        """
        return self.propagate(edge_index, x=x, edge_attr=edge_attr)
    
    def message(self, x_i, x_j, edge_attr):
        """
        x_i: Target node features [num_edges, node_dim]
        x_j: Source node features [num_edges, node_dim]
        edge_attr: Edge features [num_edges, edge_dim]
        """
        # Concatenate source, target, edge features
        combined = torch.cat([x_i, x_j, edge_attr], dim=1)
        message = self.message_mlp(combined)
        return message
    
    def update(self, aggr_out, x):
        """
        aggr_out: Aggregated messages [num_nodes, hidden_dim]
        x: Current node features [num_nodes, node_dim]
        """
        # Update with GRU
        new_x = self.gru(aggr_out, x)
        return new_x

# Full MPNN model
class MoleculeMPNN(nn.Module):
    def __init__(self, node_dim=11, edge_dim=4, hidden_dim=128, num_layers=3):
        super(MoleculeMPNN, self).__init__()
        
        # Initial embedding
        self.node_embed = nn.Linear(node_dim, hidden_dim)
        
        # MPNN layers
        self.mpnn_layers = nn.ModuleList([
            MPNNLayer(hidden_dim, edge_dim, hidden_dim) for _ in range(num_layers)
        ])
        
        # Readout
        self.readout = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Linear(hidden_dim // 2, 1)
        )
    
    def forward(self, data):
        x, edge_index, edge_attr, batch = data.x, data.edge_index, data.edge_attr, data.batch
        
        # Initial embedding
        x = self.node_embed(x)
        
        # Message passing
        for layer in self.mpnn_layers:
            x = layer(x, edge_index, edge_attr)
        
        # Global pooling
        x = global_mean_pool(x, batch)
        
        # Prediction
        out = self.readout(x)
        return out
