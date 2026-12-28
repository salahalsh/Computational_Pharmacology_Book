# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.2 ESM: Protein Language Models > ESMFold: Structure Prediction Without MSA
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch

from transformers import AutoTokenizer, EsmForProteinFolding

# Load ESMFold model
tokenizer = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1")
model = model.eval()

def predict_structure_esmfold(sequence):
    """Predict structure using ESMFold"""
    inputs = tokenizer([sequence], return_tensors="pt", add_special_tokens=False)
    
    with torch.no_grad():
        outputs = model(**inputs)
    
    # Extract 3D coordinates (shape: [seq_len, 3])
    coords = outputs.positions[-1, 0, :, :].numpy()  # Last layer, first sample, all atoms
    
    # Extract pLDDT confidence
    plddt = outputs.plddt[0, :].numpy()
    
    return coords, plddt

# Predict structure
sequence = proteins["TP53"][:100]  # First 100 residues for demo
coords, plddt = predict_structure_esmfold(sequence)

print(f"Predicted structure shape: {coords.shape}")
print(f"Mean pLDDT: {plddt.mean():.2f}")

# Save as PDB file
from Bio.PDB import PDBIO, Structure, Model, Chain, Residue, Atom
# (PDB writing code omitted for brevity; see Biopython documentation)
