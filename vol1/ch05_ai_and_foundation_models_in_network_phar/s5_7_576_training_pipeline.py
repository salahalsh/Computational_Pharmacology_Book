# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.6 Training Pipeline
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch
import torch.nn as nn

import numpy as np

import torch.optim as optim
from torch.optim.lr_scheduler import ReduceLROnPlateau
from scipy.stats import pearsonr
from sklearn.metrics import mean_squared_error

# Initialize model
drug_node_dim = 20  # Atom feature dimension from smiles_to_graph
drug_edge_dim = 6   # Bond feature dimension
model = DrugProteinInteractionPredictor(drug_node_dim, drug_edge_dim)

# Move to GPU if available
device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
model = model.to(device)

# Loss and optimizer
criterion = nn.MSELoss()
optimizer = optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-5)
scheduler = ReduceLROnPlateau(optimizer, mode='min', factor=0.5, patience=5)

# Training function
def train_epoch(model, loader, criterion, optimizer, device):
    """Train for one epoch"""
    model.train()
    total_loss = 0
    
    for drug_batch, protein_batch, affinity_batch in loader:
        drug_batch = drug_batch.to(device)
        protein_batch = protein_batch.to(device)
        affinity_batch = affinity_batch.to(device)
        
        # Forward pass
        predictions = model(drug_batch, protein_batch)
        loss = criterion(predictions, affinity_batch)
        
        # Backward pass
        optimizer.zero_grad()
        loss.backward()
        optimizer.step()
        
        total_loss += loss.item() * affinity_batch.size(0)
    
    avg_loss = total_loss / len(loader.dataset)
    return avg_loss

# Evaluation function
def evaluate(model, loader, device):
    """Evaluate model"""
    model.eval()
    predictions = []
    targets = []
    
    with torch.no_grad():
        for drug_batch, protein_batch, affinity_batch in loader:
            drug_batch = drug_batch.to(device)
            protein_batch = protein_batch.to(device)
            
            preds = model(drug_batch, protein_batch)
            
            predictions.extend(preds.cpu().numpy().flatten())
            targets.extend(affinity_batch.numpy().flatten())
    
    predictions = np.array(predictions)
    targets = np.array(targets)
    
    # Metrics
    mse = mean_squared_error(targets, predictions)
    rmse = np.sqrt(mse)
    pearson, _ = pearsonr(targets, predictions)
    
    return mse, rmse, pearson, predictions, targets

# Training loop
num_epochs = 100
best_val_mse = float('inf')

for epoch in range(num_epochs):
    # Train
    train_loss = train_epoch(model, train_loader, criterion, optimizer, device)
    
    # Validate
    val_mse, val_rmse, val_pearson, _, _ = evaluate(model, val_loader, device)
    
    # Learning rate scheduling
    scheduler.step(val_mse)
    
    # Save best model
    if val_mse < best_val_mse:
        best_val_mse = val_mse
        torch.save(model.state_dict(), 'best_model.pt')
    
    if (epoch + 1) % 10 == 0:
        print(f"Epoch {epoch+1}/{num_epochs}")
        print(f"  Train Loss: {train_loss:.4f}")
        print(f"  Val MSE: {val_mse:.4f}, RMSE: {val_rmse:.4f}, Pearson: {val_pearson:.4f}")

# Load best model and evaluate on test set
model.load_state_dict(torch.load('best_model.pt'))
test_mse, test_rmse, test_pearson, test_preds, test_targets = evaluate(model, test_loader, device)

print(f"\nTest Performance:")
print(f"  MSE: {test_mse:.4f}")
print(f"  RMSE: {test_rmse:.4f}")
print(f"  Pearson: {test_pearson:.4f}")
