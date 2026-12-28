# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.7 Polypharmacy Side Effect Prediction
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from torch_geometric.nn import GCNConv

import torch.nn as nn
import torch
import torch.nn.functional as F

class DecagonModel(nn.Module):
    """
    Graph: Nodes = drugs + proteins, Edges = drug-drug (labeled by side effect), drug-protein (binding)
    Task: Predict missing drug-drug-side effect triples
    """
    def __init__(self, num_drugs, num_proteins, num_side_effects, hidden_dim=64):
        super().__init__()
        
        # Node embeddings
        self.drug_embed = nn.Embedding(num_drugs, hidden_dim)
        self.protein_embed = nn.Embedding(num_proteins, hidden_dim)
        
        # Separate GCN for each edge type (side effect)
        self.side_effect_convs = nn.ModuleList([
            GCNConv(hidden_dim, hidden_dim) for _ in range(num_side_effects)
        ])
        
        self.drug_target_conv = GCNConv(hidden_dim, hidden_dim)
    
    def forward(self, drug_ids, protein_ids, edge_indices_dict):
        """
        edge_indices_dict: {side_effect_id: edge_index, 'drug_target': edge_index}
        """
        # Get embeddings
        drug_emb = self.drug_embed(drug_ids)
        protein_emb = self.protein_embed(protein_ids)
        
        # Message passing for drug-target edges
        combined_emb = torch.cat([drug_emb, protein_emb], dim=0)
        combined_emb = self.drug_target_conv(combined_emb, edge_indices_dict['drug_target'])
        combined_emb = F.relu(combined_emb)
        
        # Split back
        drug_emb = combined_emb[:len(drug_ids)]
        
        # Message passing for each side effect type (drug-drug)
        for i, conv in enumerate(self.side_effect_convs):
            if i in edge_indices_dict:
                drug_emb = conv(drug_emb, edge_indices_dict[i])
                drug_emb = F.relu(drug_emb)
        
        return drug_emb
    
    def predict_side_effect(self, drug_emb, drug_i, drug_j, side_effect_id):
        """Predict probability of side effect for drug pair"""
        emb_i = drug_emb[drug_i]
        emb_j = drug_emb[drug_j]
        
        # Bilinear scoring
        score = (emb_i * emb_j).sum(dim=-1)
        prob = torch.sigmoid(score)
        return prob
