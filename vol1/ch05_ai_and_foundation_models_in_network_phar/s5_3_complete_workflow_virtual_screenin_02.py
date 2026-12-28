# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.6 Applications in Drug-Target Prediction > Complete Workflow: Virtual Screening with GNNs
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Use DrugTargetGAT from earlier section
import torch
import torch.nn as nn

model = DrugTargetGAT(drug_input_dim=11, target_input_dim=1280, hidden_dim=128, num_heads=4)
optimizer = torch.optim.Adam(model.parameters(), lr=0.0001, weight_decay=1e-5)
criterion = nn.MSELoss()

# Training loop with validation
best_val_loss = float('inf')
patience = 20
patience_counter = 0

for epoch in range(300):
    # Training
    model.train()
    train_loss = 0
    for drug_batch, target_batch, labels in train_loader:
        optimizer.zero_grad()
        pred = model(drug_batch, target_batch)
        loss = criterion(pred.squeeze(), labels)
        loss.backward()
        optimizer.step()
        train_loss += loss.item()
    
    # Validation
    model.eval()
    val_loss = 0
    with torch.no_grad():
        for drug_batch, target_batch, labels in val_loader:
            pred = model(drug_batch, target_batch)
            loss = criterion(pred.squeeze(), labels)
            val_loss += loss.item()
    
    avg_val_loss = val_loss / len(val_loader)
    
    # Early stopping
    if avg_val_loss < best_val_loss:
        best_val_loss = avg_val_loss
        torch.save(model.state_dict(), "best_model.pt")
        patience_counter = 0
    else:
        patience_counter += 1
        if patience_counter >= patience:
            print(f"Early stopping at epoch {epoch+1}")
            break
    
    if (epoch + 1) % 10 == 0:
        print(f"Epoch {epoch+1}, Train Loss: {train_loss/len(train_loader):.4f}, Val Loss: {avg_val_loss:.4f}")
