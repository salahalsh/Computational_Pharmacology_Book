# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.4 Complete GNN Architecture for Drug-Protein Interaction > Protein Sequence Encoder (CNN)
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch.nn.functional as F
import torch

class ProteinEncoder(nn.Module):
    """
    CNN for protein sequence encoding.
    Multiple convolutional layers with different kernel sizes to capture motifs.
    """
    
    def __init__(self, vocab_size=22, embedding_dim=128, num_filters=64, kernel_sizes=[4, 8, 12], max_length=1200):
        super().__init__()
        
        # Embedding layer
        self.embedding = nn.Embedding(vocab_size, embedding_dim, padding_idx=0)
        
        # Multiple CNN branches with different kernel sizes
        self.convs = nn.ModuleList([
            nn.Conv1d(embedding_dim, num_filters, kernel_size)
            for kernel_size in kernel_sizes
        ])
        
        # Fully connected
        self.fc = nn.Linear(num_filters * len(kernel_sizes), 128)
        self.dropout = nn.Dropout(0.2)
    
    def forward(self, x):
        """
        Args:
            x: Protein sequence [batch_size, max_length]
        
        Returns:
            Protein embedding [batch_size, 128]
        """
        # Embedding
        x = self.embedding(x)  # [batch_size, max_length, embedding_dim]
        x = x.transpose(1, 2)  # [batch_size, embedding_dim, max_length]
        
        # Convolutions
        conv_outputs = []
        for conv in self.convs:
            conv_out = F.relu(conv(x))  # [batch_size, num_filters, seq_len - kernel_size + 1]
            pooled = F.max_pool1d(conv_out, conv_out.size(2))  # [batch_size, num_filters, 1]
            conv_outputs.append(pooled.squeeze(2))  # [batch_size, num_filters]
        
        # Concatenate
        x = torch.cat(conv_outputs, dim=1)  # [batch_size, num_filters * len(kernel_sizes)]
        
        # Fully connected
        x = self.dropout(x)
        x = self.fc(x)
        
        return x
