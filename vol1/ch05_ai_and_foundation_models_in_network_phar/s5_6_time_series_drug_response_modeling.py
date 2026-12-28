# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.6 Deep Learning for Network Dynamics > 5.6.6 Applications: Drug Response Prediction > Time-Series Drug Response Modeling
# Source file: section_5_6_deep_learning_network_dynamics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch

class DrugResponsePredictor(nn.Module):
    """
    Predict drug response trajectory over time.
    
    Inputs:
    - Patient baseline omics (genomics, transcriptomics, proteomics)
    - Drug features (molecular fingerprints, targets)
    - Historical measurements (biomarkers, adverse events)
    
    Output:
    - Response trajectory (efficacy, toxicity over time)
    """
    
    def __init__(self, omics_dim, drug_dim, hidden_dim=128):
        super().__init__()
        
        # Patient omics encoder
        self.patient_encoder = nn.Sequential(
            nn.Linear(omics_dim, 256),
            nn.ReLU(),
            nn.Dropout(0.3),
            nn.Linear(256, hidden_dim)
        )
        
        # Drug encoder
        self.drug_encoder = nn.Sequential(
            nn.Linear(drug_dim, 128),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(128, hidden_dim)
        )
        
        # Interaction module
        self.interaction = nn.Sequential(
            nn.Linear(hidden_dim * 2, 256),
            nn.ReLU(),
            nn.Linear(256, hidden_dim)
        )
        
        # Temporal model (LSTM for response evolution)
        self.temporal_model = nn.LSTM(
            input_size=hidden_dim,
            hidden_size=hidden_dim,
            num_layers=2,
            batch_first=True,
            dropout=0.2
        )
        
        # Response decoder
        self.response_decoder = nn.Sequential(
            nn.Linear(hidden_dim, 64),
            nn.ReLU(),
            nn.Linear(64, 2)  # Efficacy, toxicity
        )
    
    def forward(self, patient_omics, drug_features, num_timepoints=10):
        """
        Predict drug response over time.
        
        Args:
            patient_omics: [batch_size, omics_dim]
            drug_features: [batch_size, drug_dim]
            num_timepoints: Number of future time points to predict
        
        Returns:
            Response trajectory [batch_size, num_timepoints, 2] (efficacy, toxicity)
        """
        # Encode patient and drug
        patient_emb = self.patient_encoder(patient_omics)  # [batch, hidden_dim]
        drug_emb = self.drug_encoder(drug_features)  # [batch, hidden_dim]
        
        # Patient-drug interaction
        combined = torch.cat([patient_emb, drug_emb], dim=1)  # [batch, hidden_dim*2]
        interaction_emb = self.interaction(combined)  # [batch, hidden_dim]
        
        # Expand to sequence
        # Repeat interaction embedding for each time point
        sequence = interaction_emb.unsqueeze(1).repeat(1, num_timepoints, 1)  # [batch, num_timepoints, hidden_dim]
        
        # Temporal evolution
        temporal_out, _ = self.temporal_model(sequence)  # [batch, num_timepoints, hidden_dim]
        
        # Decode response at each time point
        response_trajectory = self.response_decoder(temporal_out)  # [batch, num_timepoints, 2]
        
        return response_trajectory

# Example usage
batch_size = 32
omics_dim = 1000  # e.g., 1000 gene expressions
drug_dim = 512    # e.g., molecular fingerprint

model = DrugResponsePredictor(omics_dim, drug_dim)

# Simulate data
patient_omics = torch.randn(batch_size, omics_dim)
drug_features = torch.randn(batch_size, drug_dim)

# Predict response over 10 weeks
response_trajectory = model(patient_omics, drug_features, num_timepoints=10)

print(f"Predicted response trajectory: {response_trajectory.shape}")  # [32, 10, 2]
