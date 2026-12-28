# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.5 Advanced Techniques and Best Practices > Over-Smoothing Problem
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from torch_geometric.nn import GCNConv

import torch.nn as nn
import torch.nn.functional as F

from torch_geometric.nn import JumpingKnowledge, global_mean_pool

class GCNWithJK(nn.Module):
    def __init__(self, input_dim, hidden_dim, num_layers=4):
        super().__init__()
        self.convs = nn.ModuleList([
            GCNConv(input_dim if i == 0 else hidden_dim, hidden_dim)
            for i in range(num_layers)
        ])
        self.jk = JumpingKnowledge(mode='cat')  # Concatenate all layers
        self.fc = nn.Linear(hidden_dim * num_layers, 1)
    
    def forward(self, x, edge_index, batch):
        xs = []
        for conv in self.convs:
            x = conv(x, edge_index)
            x = F.relu(x)
            xs.append(x)
        
        x = self.jk(xs)  # Concatenate [x1, x2, x3, x4]
        x = global_mean_pool(x, batch)
        x = self.fc(x)
        return x
