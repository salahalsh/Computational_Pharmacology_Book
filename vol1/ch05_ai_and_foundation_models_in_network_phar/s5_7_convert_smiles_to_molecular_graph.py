# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.2 Drug Molecular Graph Construction > Convert SMILES to Molecular Graph
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from rdkit import Chem
from torch_geometric.data import Data

import torch

def smiles_to_graph(smiles):
    """
    Convert SMILES to PyTorch Geometric graph.
    
    Nodes: Atoms with features [atom_type, degree, formal_charge, hybridization, aromatic]
    Edges: Bonds with features [bond_type, conjugated, in_ring]
    
    Args:
        smiles: SMILES string
    
    Returns:
        PyTorch Geometric Data object
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    
    # Atom features
    atom_features = []
    for atom in mol.GetAtoms():
        # One-hot encoding of atom type
        atom_type = [
            atom.GetAtomicNum() == x for x in [6, 7, 8, 9, 15, 16, 17, 35, 53]  # C, N, O, F, P, S, Cl, Br, I
        ]
        # Degree
        degree = [atom.GetDegree() == x for x in range(6)]
        # Formal charge
        formal_charge = [atom.GetFormalCharge()]
        # Hybridization
        hybridization = [
            atom.GetHybridization() == x 
            for x in [Chem.rdchem.HybridizationType.SP,
                     Chem.rdchem.HybridizationType.SP2,
                     Chem.rdchem.HybridizationType.SP3]
        ]
        # Aromaticity
        aromatic = [atom.GetIsAromatic()]
        
        atom_features.append(
            atom_type + degree + formal_charge + hybridization + aromatic
        )
    
    x = torch.FloatTensor(atom_features)
    
    # Bond features (edges)
    edge_indices = []
    edge_attrs = []
    
    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()
        
        # Bond type
        bond_type = [
            bond.GetBondType() == x 
            for x in [Chem.rdchem.BondType.SINGLE,
                     Chem.rdchem.BondType.DOUBLE,
                     Chem.rdchem.BondType.TRIPLE,
                     Chem.rdchem.BondType.AROMATIC]
        ]
        # Conjugated
        conjugated = [bond.GetIsConjugated()]
        # In ring
        in_ring = [bond.IsInRing()]
        
        edge_attr = bond_type + conjugated + in_ring
        
        # Add edges in both directions (undirected graph)
        edge_indices.append([i, j])
        edge_indices.append([j, i])
        edge_attrs.append(edge_attr)
        edge_attrs.append(edge_attr)
    
    edge_index = torch.LongTensor(edge_indices).t().contiguous()
    edge_attr = torch.FloatTensor(edge_attrs)
    
    # Create PyTorch Geometric Data object
    data = Data(x=x, edge_index=edge_index, edge_attr=edge_attr)
    
    return data

# Example
smiles = "CC1=C2C=C(C=CC2=NN1)C3=CC(=CN=C3)OCC(CC4=CC=CC=C4)N"
graph = smiles_to_graph(smiles)
print(f"Number of nodes (atoms): {graph.num_nodes}")
print(f"Number of edges (bonds): {graph.num_edges}")
print(f"Node feature dimension: {graph.x.shape[1]}")
print(f"Edge feature dimension: {graph.edge_attr.shape[1]}")
