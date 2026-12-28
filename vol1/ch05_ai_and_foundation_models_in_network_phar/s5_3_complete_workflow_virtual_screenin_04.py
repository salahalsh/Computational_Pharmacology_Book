# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.6 Applications in Drug-Target Prediction > Complete Workflow: Virtual Screening with GNNs
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Visualize attention weights to understand binding
from rdkit import Chem

import torch

def explain_binding_prediction(model, drug_graph, target_emb):
    """Extract attention weights from GAT to explain prediction"""
    model.eval()
    x, edge_index = drug_graph.x, drug_graph.edge_index
    
    # Forward pass with attention extraction
    with torch.no_grad():
        x, (edge_index_out, alpha) = model.drug_gat1(x, edge_index, return_attention_weights=True)
    
    # Identify atoms with highest attention
    atom_attention = torch.zeros(x.size(0))
    for i, (src, dst) in enumerate(edge_index_out.t()):
        atom_attention[dst] += alpha[i].mean()
    
    # Visualize molecule with attention highlighting
    mol = Chem.MolFromSmiles(drug_smiles)
    atom_colors = {}
    for i, att in enumerate(atom_attention):
        atom_colors[i] = (att.item(), 0, 0)  # Red intensity = attention
    
    # Draw molecule with atom coloring
    from rdkit.Chem.Draw import rdMolDraw2D
    drawer = rdMolDraw2D.MolDraw2DSVG(400, 400)
    drawer.DrawMolecule(mol, highlightAtoms=list(range(mol.GetNumAtoms())),
                        highlightAtomColors=atom_colors)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    
    # Save or display SVG
    with open("attention_viz.svg", "w") as f:
        f.write(svg)
    
    return atom_attention
