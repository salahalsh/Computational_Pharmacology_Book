# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.4 Complete GNN Architecture for Drug-Protein Interaction > Drug Graph Encoder (GAT)
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.nn import GATConv, global_mean_pool

class DrugEncoder(nn.Module):
    """
    Graph Attention Network for drug molecular graphs.
    """
    
    def __init__(self, node_feat_dim, edge_feat_dim, hidden_dim=128, num_heads=4, dropout=0.2):
        super().__init__()
        
        # GAT layers
        self.gat1 = GATConv(
            node_feat_dim,
            hidden_dim,
            heads=num_heads,
            dropout=dropout,
            edge_dim=edge_feat_dim
        )
        
        self.gat2 = GATConv(
            hidden_dim * num_heads,
            hidden_dim,
            heads=num_heads,
            dropout=dropout,
            edge_dim=edge_feat_dim
        )
        
        self.gat3 = GATConv(
            hidden_dim * num_heads,
            hidden_dim,
            heads=1,  # Single head for final layer
            dropout=dropout,
            edge_dim=edge_feat_dim
        )
        
        self.dropout = nn.Dropout(dropout)
    
    def forward(self, data):
        """
        Args:
            data: PyTorch Geometric Data object
                  - x: Node features [num_nodes, node_feat_dim]
                  - edge_index: Edge connectivity [2, num_edges]
                  - edge_attr: Edge features [num_edges, edge_feat_dim]
                  - batch: Batch assignment [num_nodes]
        
        Returns:
            Drug embedding [batch_size, hidden_dim]
        """
        x, edge_index, edge_attr, batch = data.x, data.edge_index, data.edge_attr, data.batch
        
        # GAT layer 1
        x = self.gat1(x, edge_index, edge_attr)
        x = F.relu(x)
        x = self.dropout(x)
        
        # GAT layer 2
        x = self.gat2(x, edge_index, edge_attr)
        x = F.relu(x)
        x = self.dropout(x)
        
        # GAT layer 3
        x = self.gat3(x, edge_index, edge_attr)
        
        # Global pooling
        x = global_mean_pool(x, batch)  # [batch_size, hidden_dim]
        
        return x
