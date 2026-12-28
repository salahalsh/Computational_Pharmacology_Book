# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.3 Protein Sequence Encoding > Amino Acid Encoding
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch

def protein_to_sequence_encoding(sequence, max_length=1200):
    """
    Encode protein sequence as integer sequence.
    
    Args:
        sequence: Amino acid sequence (string)
        max_length: Maximum sequence length (truncate or pad)
    
    Returns:
        Encoded sequence [max_length]
    """
    # Amino acid vocabulary (20 standard + padding + unknown)
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
    aa_to_idx = {aa: i+1 for i, aa in enumerate(amino_acids)}  # 1-20
    aa_to_idx['X'] = 21  # Unknown
    aa_to_idx['<PAD>'] = 0  # Padding
    
    # Encode
    encoded = [aa_to_idx.get(aa, aa_to_idx['X']) for aa in sequence]
    
    # Truncate or pad
    if len(encoded) > max_length:
        encoded = encoded[:max_length]
    else:
        encoded = encoded + [0] * (max_length - len(encoded))
    
    return torch.LongTensor(encoded)

# Example
sequence = "MENFQKVEKIGEGTYGVVYKARNKLTGEVVALKKIRLDTETEGVPSTAIREISLLKELRHPNIVSLQDVLMQDSRLYLIFEFLSMDLKKY"
encoded_seq = protein_to_sequence_encoding(sequence, max_length=1200)
print(f"Encoded protein shape: {encoded_seq.shape}")
