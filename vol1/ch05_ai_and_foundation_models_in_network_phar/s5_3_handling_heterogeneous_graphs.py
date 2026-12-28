# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.5 Advanced Techniques and Best Practices > Handling Heterogeneous Graphs
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch.nn.functional as F

from torch_geometric.nn import HeteroConv, GCNConv

class HeteroDrugTargetGNN(nn.Module):
    """
    Heterogeneous graph: drugs, targets, diseases
    Edge types: drug-target binding, drug-disease indication, target-disease association
    """
    def __init__(self, hidden_dim=64):
        super().__init__()
        
        # Separate embedding for each node type
        self.drug_embed = nn.Linear(128, hidden_dim)  # Drug features
        self.target_embed = nn.Linear(512, hidden_dim)  # Target features (ESM)
        self.disease_embed = nn.Linear(256, hidden_dim)  # Disease features
        
        # Heterogeneous convolution
        self.conv1 = HeteroConv({
            ('drug', 'binds', 'target'): GCNConv(-1, hidden_dim),
            ('target', 'rev_binds', 'drug'): GCNConv(-1, hidden_dim),
            ('drug', 'indicates', 'disease'): GCNConv(-1, hidden_dim),
            ('disease', 'rev_indicates', 'drug'): GCNConv(-1, hidden_dim),
            ('target', 'associates', 'disease'): GCNConv(-1, hidden_dim),
            ('disease', 'rev_associates', 'target'): GCNConv(-1, hidden_dim),
        }, aggr='sum')
        
        self.conv2 = HeteroConv({
            ('drug', 'binds', 'target'): GCNConv(-1, hidden_dim),
            ('target', 'rev_binds', 'drug'): GCNConv(-1, hidden_dim),
            # ... same edge types ...
        }, aggr='sum')
    
    def forward(self, x_dict, edge_index_dict):
        """
        x_dict: Dict of node type → feature tensor
        edge_index_dict: Dict of edge type → edge indices
        """
        # Embed each node type
        x_dict = {
            'drug': self.drug_embed(x_dict['drug']),
            'target': self.target_embed(x_dict['target']),
            'disease': self.disease_embed(x_dict['disease']),
        }
        
        # Heterogeneous message passing
        x_dict = self.conv1(x_dict, edge_index_dict)
        x_dict = {key: F.relu(x) for key, x in x_dict.items()}
        
        x_dict = self.conv2(x_dict, edge_index_dict)
        x_dict = {key: F.relu(x) for key, x in x_dict.items()}
        
        return x_dict
