# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.9 Advanced: Multi-Task Learning
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch
import torch.nn.functional as F

class MultiTaskDrugProteinModel(nn.Module):
    """
    Multi-task model: predict affinity, toxicity, and drug properties.
    """
    
    def __init__(self, drug_node_dim, drug_edge_dim):
        super().__init__()
        
        # Shared encoders
        self.drug_encoder = DrugEncoder(drug_node_dim, drug_edge_dim)
        self.protein_encoder = ProteinEncoder()
        
        # Task-specific heads
        self.affinity_head = nn.Sequential(
            nn.Linear(256, 128),
            nn.ReLU(),
            nn.Linear(128, 1)  # Affinity
        )
        
        self.toxicity_head = nn.Sequential(
            nn.Linear(128, 64),  # Only drug features
            nn.ReLU(),
            nn.Linear(64, 1),    # Toxicity probability
            nn.Sigmoid()
        )
        
        self.solubility_head = nn.Sequential(
            nn.Linear(128, 64),  # Only drug features
            nn.ReLU(),
            nn.Linear(64, 1)     # LogS
        )
    
    def forward(self, drug_graph, protein_seq):
        drug_emb = self.drug_encoder(drug_graph)
        protein_emb = self.protein_encoder(protein_seq)
        
        # Affinity (drug-protein interaction)
        combined = torch.cat([drug_emb, protein_emb], dim=1)
        affinity = self.affinity_head(combined)
        
        # Toxicity and solubility (drug-only properties)
        toxicity = self.toxicity_head(drug_emb)
        solubility = self.solubility_head(drug_emb)
        
        return affinity, toxicity, solubility

# Multi-task loss
def multi_task_loss(affinity_pred, affinity_true, toxicity_pred, toxicity_true, 
                     solubility_pred, solubility_true, weights=[1.0, 0.5, 0.5]):
    """
    Weighted sum of losses for each task.
    """
    loss_affinity = F.mse_loss(affinity_pred, affinity_true)
    loss_toxicity = F.binary_cross_entropy(toxicity_pred, toxicity_true)
    loss_solubility = F.mse_loss(solubility_pred, solubility_true)
    
    total_loss = (weights[0] * loss_affinity + 
                  weights[1] * loss_toxicity + 
                  weights[2] * loss_solubility)
    
    return total_loss
