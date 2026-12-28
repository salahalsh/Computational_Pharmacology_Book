# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.2 ESM: Protein Language Models > Practical ESM Usage
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def predict_variant_effect(wt_sequence, mutation_position, mutant_aa):
    """Predict effect of single point mutation"""
    # Wild-type embedding
    wt_emb = get_protein_embedding(wt_sequence)
    
    # Mutant sequence
    mut_sequence = list(wt_sequence)
    mut_sequence[mutation_position] = mutant_aa
    mut_sequence = "".join(mut_sequence)
    
    # Mutant embedding
    mut_emb = get_protein_embedding(mut_sequence)
    
    # Compute change in embedding (∆ embedding)
    delta_emb = np.linalg.norm(mut_emb - wt_emb)
    
    # Large delta → likely disruptive mutation
    return delta_emb

# Example: Evaluate TP53 R175H mutation (common cancer mutation)
wt_seq = proteins["TP53"]
delta = predict_variant_effect(wt_seq, mutation_position=174, mutant_aa="H")  # R→H
print(f"Mutation effect (Δ embedding): {delta:.3f}")
