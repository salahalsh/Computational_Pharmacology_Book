# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.6 Deep Learning for Network Dynamics > 5.6.2 Recurrent Neural Networks for Sequential Biological Data > Practical Implementation: Gene Expression Time Series Prediction
# Source file: section_5_6_deep_learning_network_dynamics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch
import torch.nn as nn
import numpy as np
import pandas as pd

class GeneExpressionLSTM(nn.Module):
    """
    LSTM for predicting gene expression time series.
    
    Input: Gene expression at times t-k, ..., t-1
    Output: Gene expression at time t, t+1, ..., t+m
    """
    
    def __init__(self, num_genes, hidden_size=128, num_layers=2, dropout=0.2):
        super().__init__()
        
        self.num_genes = num_genes
        self.hidden_size = hidden_size
        self.num_layers = num_layers
        
        # LSTM layers
        self.lstm = nn.LSTM(
            input_size=num_genes,
            hidden_size=hidden_size,
            num_layers=num_layers,
            dropout=dropout if num_layers > 1 else 0,
            batch_first=True  # Input shape: (batch, seq_len, features)
        )
        
        # Output projection
        self.fc = nn.Linear(hidden_size, num_genes)
    
    def forward(self, x, future_steps=1):
        """
        Forward pass.
        
        Args:
            x: Input tensor [batch_size, seq_len, num_genes]
            future_steps: Number of future time steps to predict
        
        Returns:
            Predictions [batch_size, future_steps, num_genes]
        """
        # LSTM forward
        lstm_out, (h_n, c_n) = self.lstm(x)  # lstm_out: [batch, seq_len, hidden_size]
        
        # Use last hidden state for prediction
        last_hidden = lstm_out[:, -1, :]  # [batch, hidden_size]
        
        # Predict future steps autoregressively
        predictions = []
        current_input = last_hidden
        
        for _ in range(future_steps):
            # Predict next time point
            pred = self.fc(current_input)  # [batch, num_genes]
            predictions.append(pred.unsqueeze(1))  # [batch, 1, num_genes]
            
            # Use prediction as input for next step
            current_input, (h_n, c_n) = self.lstm(pred.unsqueeze(1), (h_n, c_n))
            current_input = current_input[:, -1, :]
        
        predictions = torch.cat(predictions, dim=1)  # [batch, future_steps, num_genes]
        return predictions

# Example: Load time-series gene expression data
def load_gene_expression_timeseries(file_path):
    """
    Load gene expression time series data.
    
    Format: CSV with columns: time_point, gene1, gene2, ..., geneN
    """
    data = pd.read_csv(file_path)
    time_points = data['time_point'].values
    expression_matrix = data.drop('time_point', axis=1).values  # [num_timepoints, num_genes]
    return time_points, expression_matrix

# Create sequences for supervised learning
def create_sequences(expression_matrix, seq_length=10, forecast_horizon=5):
    """
    Create input-output sequences for training.
    
    Args:
        expression_matrix: [num_timepoints, num_genes]
        seq_length: Length of input sequence
        forecast_horizon: Number of future steps to predict
    
    Returns:
        X: Input sequences [num_samples, seq_length, num_genes]
        y: Target sequences [num_samples, forecast_horizon, num_genes]
    """
    X, y = [], []
    
    for i in range(len(expression_matrix) - seq_length - forecast_horizon + 1):
        X.append(expression_matrix[i:i+seq_length])
        y.append(expression_matrix[i+seq_length:i+seq_length+forecast_horizon])
    
    return np.array(X), np.array(y)

# Training
time_points, expression_matrix = load_gene_expression_timeseries("gene_expression_timeseries.csv")
num_genes = expression_matrix.shape[1]

# Create sequences
X, y = create_sequences(expression_matrix, seq_length=10, forecast_horizon=5)

# Convert to PyTorch tensors
X_train = torch.FloatTensor(X)
y_train = torch.FloatTensor(y)

# Initialize model
model = GeneExpressionLSTM(num_genes=num_genes, hidden_size=128, num_layers=2)
criterion = nn.MSELoss()
optimizer = torch.optim.Adam(model.parameters(), lr=0.001)

# Training loop
num_epochs = 100
for epoch in range(num_epochs):
    model.train()
    optimizer.zero_grad()
    
    # Forward pass
    predictions = model(X_train, future_steps=5)
    loss = criterion(predictions, y_train)
    
    # Backward pass
    loss.backward()
    optimizer.step()
    
    if (epoch + 1) % 10 == 0:
        print(f"Epoch {epoch+1}/{num_epochs}, Loss: {loss.item():.6f}")

# Prediction
model.eval()
with torch.no_grad():
    # Predict 10 future time points
    last_sequence = torch.FloatTensor(expression_matrix[-10:]).unsqueeze(0)  # [1, 10, num_genes]
    future_predictions = model(last_sequence, future_steps=10)
    
print(f"Predicted expression for next 10 time points: {future_predictions.shape}")
