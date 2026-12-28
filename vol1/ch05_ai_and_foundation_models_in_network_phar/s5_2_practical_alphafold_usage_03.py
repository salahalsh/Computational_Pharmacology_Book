# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.1 AlphaFold2 and AlphaFold3: Architecture and Capabilities > Practical AlphaFold Usage
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Predict structures for all proteins in a network
from pathlib import Path
import json

import pandas as pd

# Load protein network (e.g., from STRING database)
network = pd.read_csv("protein_network.csv")  # Columns: protein1, protein2, score
unique_proteins = pd.unique(network[['protein1', 'protein2']].values.ravel())

# Load sequences
sequences = pd.read_csv("protein_sequences.csv")  # Columns: protein_id, sequence
seq_dict = dict(zip(sequences['protein_id'], sequences['sequence']))

# Batch predict all proteins
queries = [(prot, seq_dict[prot]) for prot in unique_proteins if prot in seq_dict]

# Run batch prediction (parallelized)
from colabfold.batch import run_batch
run_batch(
    queries=queries,
    result_dir="./network_structures",
    num_models=1,  # Use only best model for speed
    num_recycles=3,
)

# Extract confidence scores
confidence_scores = {}
for prot in unique_proteins:
    json_file = f"./network_structures/{prot}_scores_rank_001.json"
    if Path(json_file).exists():
        with open(json_file) as f:
            scores = json.load(f)
            confidence_scores[prot] = scores['plddt'].mean()

# Filter network by structure quality
network['prot1_confidence'] = network['protein1'].map(confidence_scores)
network['prot2_confidence'] = network['protein2'].map(confidence_scores)
high_confidence_network = network[
    (network['prot1_confidence'] > 70) & 
    (network['prot2_confidence'] > 70)
]

print(f"Original network: {len(network)} edges")
print(f"High-confidence network: {len(high_confidence_network)} edges")
