# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.5 Advanced Techniques and Best Practices > Graph Pooling Methods
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn

from torch_geometric.nn import GlobalAttention

class AttentionPooling(nn.Module):
    def __init__(self, hidden_dim):
        super().__init__()
        self.gate_nn = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim),
            nn.ReLU(),
            nn.Linear(hidden_dim, 1)
        )
        self.pool = GlobalAttention(gate_nn=self.gate_nn)
    
    def forward(self, x, batch):
        return self.pool(x, batch)
