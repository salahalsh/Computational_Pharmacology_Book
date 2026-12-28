# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.5 Advanced Techniques and Best Practices > Pre-Training and Transfer Learning
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch.nn.functional as F
import torch

class MoleculeContrastiveGNN(nn.Module):
    """Pre-train GNN with contrastive learning on molecular graphs"""
    def __init__(self, input_dim, hidden_dim):
        super().__init__()
        self.encoder = MoleculeGCN(input_dim, hidden_dim)
        self.projector = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim),
            nn.ReLU(),
            nn.Linear(hidden_dim, hidden_dim)
        )
    
    def forward(self, x1, x2):
        """
        x1, x2: Two augmented views of same molecule (different atom masking, bond deletion)
        """
        z1 = self.projector(self.encoder(x1))
        z2 = self.projector(self.encoder(x2))
        return z1, z2
    
    def contrastive_loss(self, z1, z2, temperature=0.5):
        """InfoNCE loss"""
        z1 = F.normalize(z1, dim=1)
        z2 = F.normalize(z2, dim=1)
        
        logits = torch.mm(z1, z2.t()) / temperature
        labels = torch.arange(z1.size(0)).to(z1.device)
        
        loss = F.cross_entropy(logits, labels)
        return loss

# Pre-training
def pretrain_gnn():
    model = MoleculeContrastiveGNN(input_dim=11, hidden_dim=128)
    optimizer = torch.optim.Adam(model.parameters(), lr=0.001)
    
    for epoch in range(100):
        for batch in unlabeled_loader:
            # Augment: randomly mask atoms, delete bonds
            batch1 = augment(batch)
            batch2 = augment(batch)
            
            z1, z2 = model(batch1, batch2)
            loss = model.contrastive_loss(z1, z2)
            
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
    
    return model.encoder  # Return pre-trained encoder

# Fine-tuning
encoder = pretrain_gnn()
# The pretrained encoder is a MoleculeGCN that already carries a prediction head,
# so it can be fine-tuned directly on the labeled downstream task.
model = encoder
# Fine-tune on labeled data for specific task
