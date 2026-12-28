# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.4 Message Passing Neural Networks (MPNNs) > Edge Features and Bond Types
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from rdkit import Chem
from torch_geometric.data import Data

import torch

def mol_to_graph_with_edge_features(smiles):
    """Convert SMILES to graph with edge features (bond types)"""
    mol = Chem.MolFromSmiles(smiles)
    
    # ... node features (as before) ...
    
    # Edge features: bond type, conjugation, ring membership
    edge_attr = []
    for bond in mol.GetBonds():
        # Bond type: single, double, triple, aromatic
        bond_type = [0, 0, 0, 0]
        bt = bond.GetBondType()
        if bt == Chem.BondType.SINGLE:
            bond_type[0] = 1
        elif bt == Chem.BondType.DOUBLE:
            bond_type[1] = 1
        elif bt == Chem.BondType.TRIPLE:
            bond_type[2] = 1
        elif bt == Chem.BondType.AROMATIC:
            bond_type[3] = 1
        
        # Additional features
        conjugated = int(bond.GetIsConjugated())
        in_ring = int(bond.IsInRing())
        
        edge_attr.append(bond_type + [conjugated, in_ring])
    
    edge_attr_tensor = torch.tensor(edge_attr, dtype=torch.float)
    
    return Data(x=x, edge_index=edge_index, edge_attr=edge_attr_tensor)
