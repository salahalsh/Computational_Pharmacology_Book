# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.6 Deep Learning for Network Dynamics > 5.6.4 Neural Ordinary Differential Equations for Biological Systems > PHOENIX: Biologically Informed Neural ODEs for Gene Regulation
# Source file: section_5_6_deep_learning_network_dynamics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from torchdiffeq import odeint
import torch
import torch.nn as nn

class BiologicalNeuralODE(nn.Module):
    """
    Neural ODE with biological constraints (Hill-Langmuir kinetics).
    
    Models gene regulatory dynamics as continuous-time ODE:
    dx_i/dt = Σ_j w_ij * Hill(x_j) - γ_i * x_i
    
    where Hill(x) = x^n / (K^n + x^n) is Hill function
    """
    
    def __init__(self, num_genes, hidden_dim=64, hill_coefficient=2.0):
        super().__init__()
        
        self.num_genes = num_genes
        self.hill_coefficient = hill_coefficient
        
        # Neural network to parameterize regulatory weights
        self.regulation_network = nn.Sequential(
            nn.Linear(num_genes, hidden_dim),
            nn.Tanh(),
            nn.Linear(hidden_dim, hidden_dim),
            nn.Tanh(),
            nn.Linear(hidden_dim, num_genes)
        )
        
        # Learnable degradation rates (per gene)
        self.degradation_rates = nn.Parameter(torch.ones(num_genes) * 0.1)
    
    def hill_function(self, x, K=0.5):
        """
        Hill-Langmuir activation function.
        
        Args:
            x: Gene expression [batch_size, num_genes]
            K: Half-maximal concentration
        
        Returns:
            Activated expression
        """
        n = self.hill_coefficient
        return (x ** n) / (K ** n + x ** n)
    
    def forward(self, t, x):
        """
        Compute dx/dt at time t.
        
        Args:
            t: Time (scalar)
            x: Gene expression [batch_size, num_genes]
        
        Returns:
            dx/dt [batch_size, num_genes]
        """
        # Apply Hill function to model TF binding
        activated_genes = self.hill_function(x)
        
        # Regulatory interactions (gene i regulates gene j)
        regulation = self.regulation_network(activated_genes)
        
        # Gene expression dynamics: production - degradation
        # dx/dt = regulation - degradation * x
        degradation = self.degradation_rates * x
        
        dx_dt = regulation - degradation
        
        return dx_dt

class GeneRegulatoryODEModel(nn.Module):
    """Complete model with encoder, ODE, decoder"""
    
    def __init__(self, num_genes, hidden_dim=64):
        super().__init__()
        
        # Encoder: map initial expression to latent state
        self.encoder = nn.Sequential(
            nn.Linear(num_genes, hidden_dim),
            nn.ReLU(),
            nn.Linear(hidden_dim, num_genes)
        )
        
        # ODE function
        self.ode_func = BiologicalNeuralODE(num_genes, hidden_dim)
        
        # Decoder: map latent state to observable expression
        self.decoder = nn.Sequential(
            nn.Linear(num_genes, hidden_dim),
            nn.ReLU(),
            nn.Linear(hidden_dim, num_genes),
            nn.Softplus()  # Ensure positive expression values
        )
    
    def forward(self, x0, t):
        """
        Predict gene expression trajectory.
        
        Args:
            x0: Initial gene expression [batch_size, num_genes]
            t: Time points to evaluate [num_timepoints]
        
        Returns:
            Predicted expression at each time point [batch_size, num_timepoints, num_genes]
        """
        # Encode initial state
        z0 = self.encoder(x0)
        
        # Solve ODE
        # odeint integrates dx/dt from t[0] to t[-1]
        z_trajectory = odeint(
            self.ode_func,
            z0,
            t,
            method='dopri5',  # Adaptive Runge-Kutta
            rtol=1e-4,
            atol=1e-6
        )  # [num_timepoints, batch_size, num_genes]
        
        # Decode to gene expression
        z_trajectory = z_trajectory.permute(1, 0, 2)  # [batch_size, num_timepoints, num_genes]
        x_trajectory = self.decoder(z_trajectory)
        
        return x_trajectory

# Example: Model gene expression dynamics in cell cycle
num_genes = 50
model = GeneRegulatoryODEModel(num_genes, hidden_dim=64)

# Initial expression (e.g., G1 phase)
x0 = torch.rand(10, num_genes)  # 10 cells

# Time points (e.g., 0 to 24 hours, cell cycle duration)
t = torch.linspace(0, 24, 25)  # 25 time points

# Predict trajectory
expression_trajectory = model(x0, t)

print(f"Predicted expression trajectory: {expression_trajectory.shape}")  # [10, 25, 50]

# Training
criterion = nn.MSELoss()
optimizer = torch.optim.Adam(model.parameters(), lr=0.001)

# Assume we have observed data: (x0, t_obs, x_obs)
# ... training loop ...
