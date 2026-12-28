# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.4 Complete GNN Architecture for Drug-Protein Interaction > Complete Drug-Protein Interaction Predictor
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch

class DrugProteinInteractionPredictor(nn.Module):
    """
    Complete model for drug-protein interaction prediction.
    """
    
    def __init__(self, drug_node_dim, drug_edge_dim, protein_vocab_size=22):
        super().__init__()
        
        # Drug encoder (GAT)
        self.drug_encoder = DrugEncoder(
            node_feat_dim=drug_node_dim,
            edge_feat_dim=drug_edge_dim,
            hidden_dim=128,
            num_heads=4
        )
        
        # Protein encoder (CNN)
        self.protein_encoder = ProteinEncoder(
            vocab_size=protein_vocab_size,
            embedding_dim=128,
            num_filters=64
        )
        
        # Interaction prediction head
        self.interaction_fc = nn.Sequential(
            nn.Linear(128 + 128, 256),  # Concatenate drug + protein embeddings
            nn.ReLU(),
            nn.Dropout(0.3),
            nn.Linear(256, 128),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(128, 1)  # Single output: affinity
        )
    
    def forward(self, drug_graph, protein_seq):
        """
        Args:
            drug_graph: PyTorch Geometric Data (batch of molecular graphs)
            protein_seq: Encoded protein sequences [batch_size, max_length]
        
        Returns:
            Predicted affinity [batch_size, 1]
        """
        # Encode drug
        drug_emb = self.drug_encoder(drug_graph)  # [batch_size, 128]
        
        # Encode protein
        protein_emb = self.protein_encoder(protein_seq)  # [batch_size, 128]
        
        # Concatenate embeddings
        combined = torch.cat([drug_emb, protein_emb], dim=1)  # [batch_size, 256]
        
        # Predict affinity
        affinity = self.interaction_fc(combined)  # [batch_size, 1]
        
        return affinity
