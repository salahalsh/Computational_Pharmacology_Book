# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.1 AlphaFold2 and AlphaFold3: Architecture and Capabilities > Practical AlphaFold Usage
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Define protein sequences (separated by ':')
import json

complex_sequence = "MKFLVNVA...:MATETVKI..."  # Protein A : Protein B
query_name = "ProteinComplex"

queries = [(query_name, complex_sequence)]

# Run AlphaFold-Multimer
run(
    queries=queries,
    result_dir=str(results_dir),
    num_models=5,
    model_type="alphafold2_multimer_v3",  # Multimer-specific model
    num_recycles=20,  # More recycles for complexes
)

# Check interface confidence (ipTM)
with open(f"{results_dir}/{query_name}_scores_rank_001.json") as f:
    scores = json.load(f)
    print(f"ipTM: {scores['iptm']:.2f}")  # >0.8 = confident interaction
    print(f"pTM: {scores['ptm']:.2f}")
