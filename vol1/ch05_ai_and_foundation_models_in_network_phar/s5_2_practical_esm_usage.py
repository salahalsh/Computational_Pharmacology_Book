# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.2 ESM: Protein Language Models > Practical ESM Usage
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

import torch
from transformers import AutoTokenizer, EsmModel
import numpy as np

# Load ESM-2 model (650M parameters)
tokenizer = AutoTokenizer.from_pretrained("facebook/esm2_t33_650M_UR50D")
model = EsmModel.from_pretrained("facebook/esm2_t33_650M_UR50D")
model.eval()  # Evaluation mode

def get_protein_embedding(sequence):
    """Extract sequence-level embedding (mean pooling over residues)"""
    # Tokenize
    inputs = tokenizer(sequence, return_tensors="pt", padding=True, truncation=True, max_length=1024)
    
    # Forward pass
    with torch.no_grad():
        outputs = model(**inputs)
    
    # Extract embeddings (shape: [1, seq_len, 1280])
    embeddings = outputs.last_hidden_state
    
    # Mean pool over sequence (shape: [1280])
    sequence_embedding = embeddings.mean(dim=1).squeeze().numpy()
    
    return sequence_embedding

# Example: Embed proteins in a network
proteins = {
    "TP53": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRHKKLMFKTEGPDSD",
    "MDM2": "MCNTNMSVPTDGAVTTSQIPASEQETLVRPKPLLLKLLKSVGAQKDTYTMKEVLFYLGQYIMTKRLYDEKQQHIVYCSNDLLGDLFGVPSFSVKEHRKIYTMIYRNLVVVNQQESSDSGTSVSEN...",
}

# Embed all proteins
embeddings = {name: get_protein_embedding(seq) for name, seq in proteins.items()}

# Compute similarity matrix (cosine similarity)
from sklearn.metrics.pairwise import cosine_similarity

protein_names = list(embeddings.keys())
embedding_matrix = np.array([embeddings[name] for name in protein_names])

similarity = cosine_similarity(embedding_matrix)
print("Protein similarity matrix:")
print(pd.DataFrame(similarity, index=protein_names, columns=protein_names))
