# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.5 Dataset Class and DataLoader
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch

from torch.utils.data import Dataset as TorchDataset
from torch_geometric.data import Batch

class DrugProteinDataset(TorchDataset):
    """Custom dataset for drug-protein pairs"""
    
    def __init__(self, dataframe, max_protein_len=1200):
        self.dataframe = dataframe.reset_index(drop=True)
        self.max_protein_len = max_protein_len
    
    def __len__(self):
        return len(self.dataframe)
    
    def __getitem__(self, idx):
        row = self.dataframe.iloc[idx]
        
        # Convert SMILES to graph
        drug_graph = smiles_to_graph(row['smiles'])
        if drug_graph is None:
            # Guard against invalid SMILES (smiles_to_graph returns None);
            # filter these out of the DataFrame before constructing the dataset.
            raise ValueError(f"Invalid SMILES at index {idx}: {row['smiles']}")
        
        # Encode protein sequence
        protein_seq = protein_to_sequence_encoding(row['sequence'], self.max_protein_len)
        
        # Affinity label
        affinity = torch.FloatTensor([row['pKd']])
        
        return drug_graph, protein_seq, affinity

def collate_fn(batch):
    """Custom collate function for batching"""
    drug_graphs, protein_seqs, affinities = zip(*batch)
    
    # Batch drug graphs
    drug_batch = Batch.from_data_list(drug_graphs)
    
    # Stack protein sequences
    protein_batch = torch.stack(protein_seqs)
    
    # Stack affinities
    affinity_batch = torch.stack(affinities)
    
    return drug_batch, protein_batch, affinity_batch

# Create datasets
train_dataset = DrugProteinDataset(train_df)
val_dataset = DrugProteinDataset(val_df)
test_dataset = DrugProteinDataset(test_df)

# Create dataloaders
from torch.utils.data import DataLoader

train_loader = DataLoader(train_dataset, batch_size=32, shuffle=True, collate_fn=collate_fn)
val_loader = DataLoader(val_dataset, batch_size=32, shuffle=False, collate_fn=collate_fn)
test_loader = DataLoader(test_dataset, batch_size=32, shuffle=False, collate_fn=collate_fn)
