# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.6 Deep Learning for Network Dynamics > 5.6.7 Applications: Disease Progression Modeling > Longitudinal Disease Progression
# Source file: section_5_6_deep_learning_network_dynamics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch.nn as nn
import torch

class DiseaseProgressionModel(nn.Module):
    """
    Model disease progression using Neural ODE + attention.
    
    Captures:
    - Continuous disease dynamics (Neural ODE)
    - Irregular clinical visits (attention over observations)
    - Patient heterogeneity (patient-specific parameters)
    """
    
    def __init__(self, biomarker_dim, hidden_dim=64):
        super().__init__()
        
        # Patient-specific embedding
        self.patient_encoder = nn.Sequential(
            nn.Linear(biomarker_dim, 128),
            nn.ReLU(),
            nn.Linear(128, hidden_dim)
        )
        
        # Neural ODE for continuous dynamics
        class ProgressionODE(nn.Module):
            def __init__(self, hidden_dim):
                super().__init__()
                self.net = nn.Sequential(
                    nn.Linear(hidden_dim, 128),
                    nn.Tanh(),
                    nn.Linear(128, hidden_dim)
                )
            
            def forward(self, t, z):
                return self.net(z)
        
        self.ode_func = ProgressionODE(hidden_dim)
        
        # Decoder: latent state → biomarkers
        self.decoder = nn.Sequential(
            nn.Linear(hidden_dim, 128),
            nn.ReLU(),
            nn.Linear(128, biomarker_dim)
        )
        
        # Attention over observations
        self.attention = TemporalAttention(hidden_dim, num_heads=4)
    
    def forward(self, baseline_biomarkers, observation_times):
        """
        Predict disease state at future time points.
        
        Args:
            baseline_biomarkers: [batch_size, biomarker_dim]
            observation_times: [num_observations] (e.g., years: [0, 1, 2, 3, 5])
        
        Returns:
            Predicted biomarkers at each observation time
        """
        # Encode patient
        z0 = self.patient_encoder(baseline_biomarkers)  # [batch, hidden_dim]
        
        # Solve ODE from baseline to each observation time
        z_trajectory = odeint(
            self.ode_func,
            z0,
            observation_times,
            method='dopri5'
        )  # [num_obs, batch, hidden_dim]
        
        z_trajectory = z_trajectory.permute(1, 0, 2)  # [batch, num_obs, hidden_dim]
        
        # Apply attention (model can focus on relevant past observations)
        z_attended, _ = self.attention(z_trajectory)
        
        # Decode to biomarkers
        biomarker_predictions = self.decoder(z_attended)  # [batch, num_obs, biomarker_dim]
        
        return biomarker_predictions

# Example: Predict Alzheimer's progression over 5 years
biomarker_dim = 20  # e.g., MRI volumes, CSF proteins, cognitive scores
model = DiseaseProgressionModel(biomarker_dim)

# Baseline measurements
baseline = torch.randn(10, biomarker_dim)  # 10 patients

# Observation times (years)
times = torch.tensor([0.0, 0.5, 1.0, 2.0, 3.0, 5.0])

# Predict progression
predictions = model(baseline, times)

print(f"Predicted biomarkers: {predictions.shape}")  # [10, 6, 20]
