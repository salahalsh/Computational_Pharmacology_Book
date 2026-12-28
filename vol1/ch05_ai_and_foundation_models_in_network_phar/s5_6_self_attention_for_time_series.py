# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.6 Deep Learning for Network Dynamics > 5.6.5 Attention Mechanisms for Temporal Dependencies > Self-Attention for Time Series
# Source file: section_5_6_deep_learning_network_dynamics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch

import numpy as np

class TemporalAttention(nn.Module):
    """
    Self-attention mechanism for time series.
    Allows model to focus on relevant past time points.
    """
    
    def __init__(self, hidden_dim, num_heads=4):
        super().__init__()
        
        self.hidden_dim = hidden_dim
        self.num_heads = num_heads
        self.head_dim = hidden_dim // num_heads
        
        assert hidden_dim % num_heads == 0, "hidden_dim must be divisible by num_heads"
        
        # Linear projections for Q, K, V
        self.W_q = nn.Linear(hidden_dim, hidden_dim)
        self.W_k = nn.Linear(hidden_dim, hidden_dim)
        self.W_v = nn.Linear(hidden_dim, hidden_dim)
        
        # Output projection
        self.W_o = nn.Linear(hidden_dim, hidden_dim)
    
    def forward(self, x):
        """
        Args:
            x: Input sequence [batch_size, seq_len, hidden_dim]
        
        Returns:
            Attention output [batch_size, seq_len, hidden_dim]
        """
        batch_size, seq_len, _ = x.shape
        
        # Linear projections
        Q = self.W_q(x)  # [batch, seq_len, hidden_dim]
        K = self.W_k(x)
        V = self.W_v(x)
        
        # Reshape for multi-head attention
        Q = Q.view(batch_size, seq_len, self.num_heads, self.head_dim).transpose(1, 2)  # [batch, heads, seq_len, head_dim]
        K = K.view(batch_size, seq_len, self.num_heads, self.head_dim).transpose(1, 2)
        V = V.view(batch_size, seq_len, self.num_heads, self.head_dim).transpose(1, 2)
        
        # Scaled dot-product attention
        scores = torch.matmul(Q, K.transpose(-2, -1)) / np.sqrt(self.head_dim)  # [batch, heads, seq_len, seq_len]
        attn_weights = torch.softmax(scores, dim=-1)
        
        # Apply attention to values
        attended = torch.matmul(attn_weights, V)  # [batch, heads, seq_len, head_dim]
        
        # Concatenate heads
        attended = attended.transpose(1, 2).contiguous().view(batch_size, seq_len, self.hidden_dim)
        
        # Output projection
        output = self.W_o(attended)
        
        return output, attn_weights

class TemporalTransformerEncoder(nn.Module):
    """Transformer encoder for temporal data"""
    
    def __init__(self, input_dim, hidden_dim=128, num_heads=4, num_layers=2, dropout=0.1):
        super().__init__()
        
        # Input projection
        self.input_proj = nn.Linear(input_dim, hidden_dim)
        
        # Positional encoding
        self.positional_encoding = nn.Parameter(torch.randn(1, 1000, hidden_dim))  # Max seq_len=1000
        
        # Transformer layers
        self.layers = nn.ModuleList([
            nn.TransformerEncoderLayer(
                d_model=hidden_dim,
                nhead=num_heads,
                dim_feedforward=hidden_dim * 4,
                dropout=dropout,
                batch_first=True
            )
            for _ in range(num_layers)
        ])
        
        # Output
        self.output_proj = nn.Linear(hidden_dim, input_dim)
    
    def forward(self, x):
        """
        Args:
            x: [batch_size, seq_len, input_dim]
        Returns:
            [batch_size, seq_len, input_dim]
        """
        batch_size, seq_len, _ = x.shape
        
        # Project to hidden dimension
        x = self.input_proj(x)
        
        # Add positional encoding
        x = x + self.positional_encoding[:, :seq_len, :]
        
        # Transformer layers
        for layer in self.layers:
            x = layer(x)
        
        # Project to output
        output = self.output_proj(x)
        
        return output
