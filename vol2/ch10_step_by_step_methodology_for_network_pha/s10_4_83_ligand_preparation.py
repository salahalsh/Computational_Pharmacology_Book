# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.3 Ligand Preparation
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from rdkit import Chem
from rdkit.Chem import AllChem

def smiles_to_3d(smiles, output_file='ligand.pdb'):
    """
    Convert SMILES to 3D structure
    
    Parameters:
    -----------
    smiles : str
        SMILES string of compound
    output_file : str
        Output PDB filename
        
    Returns:
    --------
    rdkit.Chem.Mol : RDKit molecule object
    """
    # Create molecule from SMILES
    mol = Chem.MolFromSmiles(smiles)
    
    if mol is None:
        print("❌ Error: Invalid SMILES")
        return None
    
    # Add hydrogens
    mol = Chem.AddHs(mol)
    
    # Generate 3D coordinates
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Optimize geometry (MMFF force field)
    AllChem.MMFFOptimizeMolecule(mol)
    
    # Save as PDB
    Chem.MolToPDBFile(mol, output_file)
    
    print(f"✅ 3D ligand structure saved: {output_file}")
    print(f"   - Atoms: {mol.GetNumAtoms()}")
    print(f"   - Bonds: {mol.GetNumBonds()}")
    
    return mol

# Example: Metformin
metformin_smiles = 'CN(C)C(=N)NC(=N)N'
mol = smiles_to_3d(metformin_smiles, 'metformin.pdb')

# Example: Berberine
berberine_smiles = 'COc1ccc2cc3[n+](cc2c1OC)CCc4cc5OCOc5cc4-3'
mol = smiles_to_3d(berberine_smiles, 'berberine.pdb')
