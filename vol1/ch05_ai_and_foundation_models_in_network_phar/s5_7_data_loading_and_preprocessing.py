# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.1 Dataset Preparation > Data Loading and Preprocessing
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import numpy as np
import json
from rdkit import Chem
from rdkit.Chem import AllChem
import torch
from torch_geometric.data import Data, Dataset

# Load Davis dataset
def load_davis_dataset(data_dir="./data/davis"):
    """
    Load Davis dataset for kinase inhibitors.
    
    Returns:
        drugs: Dict of {drug_id: SMILES}
        proteins: Dict of {protein_id: sequence}
        affinities: DataFrame with columns [drug_id, protein_id, affinity]
    """
    # Load drug SMILES
    with open(f"{data_dir}/ligands_can.txt") as f:
        ligands = json.load(f)
    drugs = {i: smiles for i, smiles in enumerate(ligands)}
    
    # Load protein sequences
    with open(f"{data_dir}/proteins.txt") as f:
        proteins_seq = json.load(f)
    proteins = {i: seq for i, seq in enumerate(proteins_seq)}
    
    # Load affinity matrix (68 drugs × 442 proteins)
    affinities_matrix = pd.read_csv(f"{data_dir}/Y", header=None, sep=' ')
    
    # Convert to long format
    affinity_data = []
    for i, drug_id in enumerate(drugs.keys()):
        for j, protein_id in enumerate(proteins.keys()):
            affinity = affinities_matrix.iloc[i, j]
            affinity_data.append({
                'drug_id': drug_id,
                'protein_id': protein_id,
                'smiles': drugs[drug_id],
                'sequence': proteins[protein_id],
                'affinity': affinity  # Raw Kd in nM
            })
    
    affinity_df = pd.DataFrame(affinity_data)
    
    # Convert to pKd (normalized affinity)
    # pKd = -log10(Kd / 1e9)  where Kd is in nM
    affinity_df['pKd'] = -np.log10((affinity_df['affinity'] * 1e-9) + 1e-10)
    
    return drugs, proteins, affinity_df

drugs, proteins, affinity_df = load_davis_dataset()

print(f"Number of drugs: {len(drugs)}")
print(f"Number of proteins: {len(proteins)}")
print(f"Number of drug-protein pairs: {len(affinity_df)}")
print(f"Affinity range: {affinity_df['pKd'].min():.2f} - {affinity_df['pKd'].max():.2f}")
print(f"\nSample data:")
print(affinity_df.head())
