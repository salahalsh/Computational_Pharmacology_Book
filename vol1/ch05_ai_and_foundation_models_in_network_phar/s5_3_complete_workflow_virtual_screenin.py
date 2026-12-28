# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.6 Applications in Drug-Target Prediction > Complete Workflow: Virtual Screening with GNNs
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch

import numpy as np

import pandas as pd
from rdkit import Chem

# Load binding affinity data (e.g., from BindingDB, ChEMBL)
df = pd.read_csv("binding_data.csv")  # Columns: drug_smiles, target_uniprot, IC50

# Convert to graphs
drug_graphs = []
target_embeddings = []
ic50_labels = []

# Load pre-trained ESM-2 for target encoding
from transformers import EsmModel, EsmTokenizer
esm_model = EsmModel.from_pretrained("facebook/esm2_t33_650M_UR50D")
esm_tokenizer = EsmTokenizer.from_pretrained("facebook/esm2_t33_650M_UR50D")

for idx, row in df.iterrows():
    # Drug: molecular graph
    drug_graph = smiles_to_graph(row['drug_smiles'])
    if drug_graph is None:
        continue
    
    # Target: ESM-2 embedding
    target_seq = get_protein_sequence(row['target_uniprot'])  # From UniProt
    inputs = esm_tokenizer(target_seq, return_tensors="pt")
    with torch.no_grad():
        target_emb = esm_model(**inputs).last_hidden_state.mean(dim=1).squeeze()
    
    # Label: IC50 (convert to -log10 scale for numerical stability)
    ic50 = row['IC50']  # in nM
    pic50 = -np.log10(ic50 * 1e-9)  # Convert to pIC50
    
    drug_graphs.append(drug_graph)
    target_embeddings.append(target_emb)
    ic50_labels.append(pic50)

# Create PyTorch datasets
from torch.utils.data import Dataset, DataLoader

class DrugTargetDataset(Dataset):
    def __init__(self, drug_graphs, target_embeddings, labels):
        self.drug_graphs = drug_graphs
        self.target_embeddings = target_embeddings
        self.labels = labels
    
    def __len__(self):
        return len(self.labels)
    
    def __getitem__(self, idx):
        return self.drug_graphs[idx], self.target_embeddings[idx], self.labels[idx]

dataset = DrugTargetDataset(drug_graphs, target_embeddings, ic50_labels)
train_loader = DataLoader(dataset, batch_size=32, shuffle=True)
