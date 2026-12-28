# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.5 Foundation Models for Multi-Omics Integration > 5.5.4 Cross-Modal Contrastive Learning for Multi-Omics Integration > Feature Fusion Module
# Source file: section_5_5_foundation_models_multiomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch

class CrossModalityFeatureFusion(nn.Module):
    """
    Fuse aligned modality embeddings into unified representation.
    Uses attention mechanism to weight modalities.
    """
    
    def __init__(self, embedding_dim=128, num_modalities=3, fusion_dim=64):
        super().__init__()
        
        # Attention weights for each modality
        self.attention = nn.Sequential(
            nn.Linear(embedding_dim * num_modalities, 128),
            nn.ReLU(),
            nn.Linear(128, num_modalities),
            nn.Softmax(dim=1)
        )
        
        # Fusion network
        self.fusion = nn.Sequential(
            nn.Linear(embedding_dim * num_modalities, 256),
            nn.ReLU(),
            nn.Dropout(0.3),
            nn.Linear(256, fusion_dim)
        )
    
    def forward(self, z_combined):
        """
        Fuse modality embeddings with learned attention.
        
        Args:
            z_combined: Concatenated embeddings [batch_size, embedding_dim * num_modalities]
        
        Returns:
            Fused representation [batch_size, fusion_dim]
        """
        # Compute attention weights
        attn_weights = self.attention(z_combined)  # [batch_size, num_modalities]
        
        # Apply attention (modulate each modality's contribution)
        batch_size, total_dim = z_combined.size()
        embedding_dim = total_dim // attn_weights.size(1)
        
        weighted_embeddings = []
        for i in range(attn_weights.size(1)):
            start = i * embedding_dim
            end = (i + 1) * embedding_dim
            modality_emb = z_combined[:, start:end]
            weighted_emb = modality_emb * attn_weights[:, i:i+1]
            weighted_embeddings.append(weighted_emb)
        
        weighted_combined = torch.cat(weighted_embeddings, dim=1)
        
        # Fuse
        z_fused = self.fusion(weighted_combined)
        
        return z_fused, attn_weights
