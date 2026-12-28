# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.5 Advanced Techniques and Best Practices > Over-Smoothing Problem
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch.nn.functional as F

class GCNWithResidual(nn.Module):
    def forward(self, x, edge_index):
        identity = x
        x = self.conv(x, edge_index)
        x = F.relu(x)
        x = x + identity  # Residual connection
        return x
