# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.5 Foundation Models for Multi-Omics Integration > 5.5.2 Genomic Foundation Models > Practical Implementation: Variant Effect Prediction with Nucleotide Transformer
# Source file: section_5_5_foundation_models_multiomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from transformers import AutoTokenizer, AutoModelForSequenceClassification
import torch

# Load Nucleotide Transformer
model_name = "InstaDeepAI/nucleotide-transformer-500m-human-ref"
tokenizer = AutoTokenizer.from_pretrained(model_name)
model = AutoModelForSequenceClassification.from_pretrained(model_name, num_labels=2)  # Benign vs. Pathogenic

def predict_variant_effect(ref_sequence, alt_sequence):
    """
    Predict effect of genomic variant using Nucleotide Transformer.
    
    Args:
        ref_sequence: Reference DNA sequence (e.g., "ATCGATCGATCG...")
        alt_sequence: Alternate DNA sequence with variant
    
    Returns:
        Variant effect score (higher = more pathogenic)
    """
    # Tokenize sequences
    ref_tokens = tokenizer(ref_sequence, return_tensors="pt", max_length=512, truncation=True)
    alt_tokens = tokenizer(alt_sequence, return_tensors="pt", max_length=512, truncation=True)
    
    # Get model embeddings
    with torch.no_grad():
        ref_output = model(**ref_tokens, output_hidden_states=True)
        alt_output = model(**alt_tokens, output_hidden_states=True)
        
        # Compare embeddings
        ref_embedding = ref_output.hidden_states[-1].mean(dim=1)  # Average pooling
        alt_embedding = alt_output.hidden_states[-1].mean(dim=1)
        
        # Variant effect score: L2 distance between embeddings
        effect_score = torch.nn.functional.pairwise_distance(ref_embedding, alt_embedding).item()
    
    return effect_score

# Example: Predict effect of SNP in TP53
ref_seq = "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATGGATGATTTGATGCTGTCCCCGGACGATATTGAACAATGGTTCACTGAAGACCCAGGTCCAGATGAAGCTCCCAGAATGCCAGAGGCTGCTCCCCCCGTGGCCCCTGCACCAGCAGCTCCTACACCGGCGGCCCCTGCACCAGCCCCCTCCTGGCCCCTGTCATCTTCT"
alt_seq = "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATGGATGATTTGATGCTGTCCCCGGACGATATTGAACAATGGTTCACTGAAGACCCAGGTCCAGATGAAGCTCCCAGAATGCCAGAGGCTGCTCCCCCCGTGGCCCCTGCACCAGCAGCTCCTACACCGGCGGCCCCTGCACCAGCCCCCTCCTGGCCCCTGTCATCTTCTG"  # G->T at position

effect = predict_variant_effect(ref_seq, alt_seq)
print(f"Variant effect score: {effect:.4f}")  # Higher = more disruptive
