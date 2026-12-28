# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.4 Structure-Based Network Construction > Complete Workflow: Structure-Based PPI Network Construction
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Load experimental PPI data (e.g., from STRING, BioGRID)
import pandas as pd
import networkx as nx

exp_interactions = pd.read_csv("experimental_ppis.csv")  # Columns: protein1, protein2, score

# Combine AlphaFold predictions + experimental data
# Use ensemble approach: weighted average

def integrate_predictions(af_score, exp_score, af_weight=0.5, exp_weight=0.5):
    """Combine AlphaFold and experimental scores"""
    return af_weight * af_score + exp_weight * exp_score

# Create integrated network
integrated_scores = {}

for prot1, prot2 in all_pairs:
    af_score = interaction_scores.get((prot1, prot2), 0)
    
    # Check if experimental evidence exists
    exp_row = exp_interactions[
        ((exp_interactions['protein1'] == prot1) & (exp_interactions['protein2'] == prot2)) |
        ((exp_interactions['protein1'] == prot2) & (exp_interactions['protein2'] == prot1))
    ]
    
    exp_score = exp_row['score'].values[0] if len(exp_row) > 0 else 0
    
    # Integrate
    integrated = integrate_predictions(af_score, exp_score)
    if integrated > 0.5:
        integrated_scores[(prot1, prot2)] = integrated

# Build integrated network
G_integrated = nx.Graph()
for (prot1, prot2), score in integrated_scores.items():
    G_integrated.add_edge(prot1, prot2, weight=score)
