# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.5 Foundation Models for Multi-Omics Integration > 5.5.4 Cross-Modal Contrastive Learning for Multi-Omics Integration > scMDCF: Single-Cell Multi-Omics Deep Contrastive Fusion
# Source file: section_5_5_foundation_models_multiomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch
import torch.nn as nn
import torch.nn.functional as F

class CrossModalityContrastiveModule(nn.Module):
    """
    Cross-modality contrastive learning for multi-omics integration.
    Harmonizes representations across genomics, transcriptomics, proteomics.
    """
    
    def __init__(self, modality_dims, embedding_dim=128, temperature=0.07):
        super().__init__()
        
        self.temperature = temperature
        
        # Modality-specific encoders
        self.rna_encoder = nn.Sequential(
            nn.Linear(modality_dims['rna'], 256),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(256, embedding_dim)
        )
        
        self.atac_encoder = nn.Sequential(
            nn.Linear(modality_dims['atac'], 256),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(256, embedding_dim)
        )
        
        self.protein_encoder = nn.Sequential(
            nn.Linear(modality_dims['protein'], 128),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(128, embedding_dim)
        )
    
    def forward(self, rna, atac, protein=None):
        """
        Forward pass: encode each modality, apply contrastive loss.
        
        Args:
            rna: RNA expression [batch_size, n_genes]
            atac: ATAC-seq peaks [batch_size, n_peaks]
            protein: Protein abundance [batch_size, n_proteins] (optional)
        
        Returns:
            Embeddings and contrastive loss
        """
        # Encode each modality
        z_rna = F.normalize(self.rna_encoder(rna), dim=1)  # L2 normalize
        z_atac = F.normalize(self.atac_encoder(atac), dim=1)
        
        if protein is not None:
            z_protein = F.normalize(self.protein_encoder(protein), dim=1)
        
        # Contrastive loss: pull positive pairs together, push negatives apart
        loss = 0
        
        # RNA-ATAC contrastive loss
        loss += self.infonce_loss(z_rna, z_atac)
        
        # RNA-Protein contrastive loss
        if protein is not None:
            loss += self.infonce_loss(z_rna, z_protein)
            loss += self.infonce_loss(z_atac, z_protein)
        
        # Concatenate embeddings
        if protein is not None:
            z_combined = torch.cat([z_rna, z_atac, z_protein], dim=1)
        else:
            z_combined = torch.cat([z_rna, z_atac], dim=1)
        
        return z_combined, loss
    
    def infonce_loss(self, z_i, z_j):
        """
        InfoNCE contrastive loss.
        
        Args:
            z_i, z_j: Embeddings from two modalities [batch_size, embedding_dim]
        
        Returns:
            Contrastive loss
        """
        batch_size = z_i.size(0)
        
        # Compute similarity matrix
        similarity_matrix = torch.mm(z_i, z_j.t()) / self.temperature  # [batch, batch]
        
        # Positive pairs: diagonal elements (same cell, different modality)
        # Negative pairs: off-diagonal elements (different cells)
        
        # Labels: positive pairs are on the diagonal
        labels = torch.arange(batch_size).to(z_i.device)
        
        # Cross-entropy loss
        loss_i = F.cross_entropy(similarity_matrix, labels)
        loss_j = F.cross_entropy(similarity_matrix.t(), labels)
        
        loss = (loss_i + loss_j) / 2
        return loss

# Example Usage
modality_dims = {
    'rna': 2000,  # 2000 highly variable genes
    'atac': 5000,  # 5000 accessible chromatin peaks
    'protein': 100  # 100 surface proteins (CITE-seq)
}

model = CrossModalityContrastiveModule(modality_dims, embedding_dim=128)

# Training loop
optimizer = torch.optim.Adam(model.parameters(), lr=0.001)

for epoch in range(100):
    for batch_rna, batch_atac, batch_protein in dataloader:
        optimizer.zero_grad()
        
        embeddings, loss = model(batch_rna, batch_atac, batch_protein)
        
        loss.backward()
        optimizer.step()
    
    if (epoch + 1) % 10 == 0:
        print(f"Epoch {epoch+1}, Loss: {loss.item():.4f}")
