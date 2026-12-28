# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.2 ESM: Protein Language Models > Practical ESM Usage
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch

import numpy as np

def get_residue_embeddings(sequence):
    """Extract per-residue embeddings"""
    inputs = tokenizer(sequence, return_tensors="pt")
    
    with torch.no_grad():
        outputs = model(**inputs)
    
    # Shape: [seq_len, 1280] (remove batch and special tokens)
    residue_embeddings = outputs.last_hidden_state[0, 1:-1, :].numpy()
    
    return residue_embeddings

# Predict binding sites using residue embeddings
from sklearn.ensemble import RandomForestClassifier

# Assume we have training data: sequences + binding site annotations
# Train a classifier: embedding → binding site (0/1)

sequence = proteins["TP53"]
residue_emb = get_residue_embeddings(sequence)

# Train classifier (example with dummy data)
# X_train: residue embeddings, y_train: binding site labels (0/1)
clf = RandomForestClassifier(n_estimators=100, random_state=42)
# clf.fit(X_train, y_train)

# Predict binding sites for new protein
binding_site_probs = clf.predict_proba(residue_emb)[:, 1]

# Identify high-confidence binding residues
binding_residues = np.where(binding_site_probs > 0.7)[0]
print(f"Predicted binding residues: {binding_residues}")
