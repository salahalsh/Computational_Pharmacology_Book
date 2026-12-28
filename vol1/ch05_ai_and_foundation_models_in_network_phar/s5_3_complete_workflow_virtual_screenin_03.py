# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.6 Applications in Drug-Target Prediction > Complete Workflow: Virtual Screening with GNNs
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Load best model
import torch

from torch_geometric.data import Batch

model.load_state_dict(torch.load("best_model.pt"))
model.eval()

# Screen new molecules
candidate_smiles = [...]  # 10,000 SMILES from chemical library
target_seq = "MKTFF..."  # Protein target sequence

# Encode target once
with torch.no_grad():
    target_inputs = esm_tokenizer(target_seq, return_tensors="pt")
    target_emb = esm_model(**target_inputs).last_hidden_state.mean(dim=1)

# Predict IC50 for all candidates
predictions = []
for smiles in candidate_smiles:
    drug_graph = smiles_to_graph(smiles)
    if drug_graph is None:
        predictions.append((smiles, float('inf')))
        continue
    
    # Wrap the single graph in a batch so global_mean_pool receives a batch vector
    drug_batch = Batch.from_data_list([drug_graph])
    with torch.no_grad():
        pred_pic50 = model(drug_batch, target_emb).item()
        pred_ic50 = 10**(-pred_pic50) * 1e9  # Convert back to nM
        predictions.append((smiles, pred_ic50))

# Rank by predicted IC50
predictions.sort(key=lambda x: x[1])

# Top 100 candidates for experimental validation
top_candidates = predictions[:100]
print("Top 10 predicted binders:")
for smiles, ic50 in top_candidates[:10]:
    print(f"  {smiles}: {ic50:.2f} nM")
