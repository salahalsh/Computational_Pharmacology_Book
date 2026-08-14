# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.6 Analyzing Docking Results
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from Bio.PDB import PDBParser, NeighborSearch
import numpy as np

def analyze_interactions(receptor_pdb, ligand_pdb, distance_cutoff=4.0):
    """
    Analyze protein-ligand interactions
    
    Parameters:
    -----------
    receptor_pdb : str
        Protein PDB file
    ligand_pdb : str
        Ligand PDB file (converted from PDBQT)
    distance_cutoff : float
        Distance cutoff for interactions (Angstroms)
        
    Returns:
    --------
    dict : Interaction analysis
    """
    parser = PDBParser(QUIET=True)
    
    # Load structures
    protein = parser.get_structure('protein', receptor_pdb)
    ligand = parser.get_structure('ligand', ligand_pdb)
    
    # Get all atoms
    protein_atoms = [atom for atom in protein.get_atoms()]
    ligand_atoms = [atom for atom in ligand.get_atoms()]
    
    # Find interacting residues
    ns = NeighborSearch(protein_atoms)
    
    interacting_residues = set()
    interactions = {
        'hydrophobic': [],
        'hydrogen_bonds': [],
        'salt_bridges': []
    }
    
    for lig_atom in ligand_atoms:
        # Find protein atoms within cutoff
        nearby = ns.search(lig_atom.coord, distance_cutoff)
        
        for prot_atom in nearby:
            residue = prot_atom.get_parent()
            res_name = residue.get_resname()
            res_id = residue.id[1]
            chain = residue.get_parent().id
            
            interacting_residues.add(f"{chain}:{res_name}{res_id}")
            
            # Classify interaction type (simplified)
            distance = np.linalg.norm(lig_atom.coord - prot_atom.coord)
            
            # Hydrogen bonds (N/O atoms, distance < 3.5Å)
            if distance < 3.5 and lig_atom.element in ['N', 'O'] and prot_atom.element in ['N', 'O']:
                interactions['hydrogen_bonds'].append({
                    'residue': f"{chain}:{res_name}{res_id}",
                    'distance': distance
                })
            
            # Hydrophobic (C atoms, distance < 4.0Å)
            elif lig_atom.element == 'C' and prot_atom.element == 'C':
                interactions['hydrophobic'].append({
                    'residue': f"{chain}:{res_name}{res_id}",
                    'distance': distance
                })
    
    # Remove duplicates
    for key in interactions:
        seen = set()
        unique = []
        for item in interactions[key]:
            if item['residue'] not in seen:
                seen.add(item['residue'])
                unique.append(item)
        interactions[key] = unique
    
    print(f"✅ Interaction Analysis:")
    print(f"   - Interacting residues: {len(interacting_residues)}")
    print(f"   - Hydrogen bonds: {len(interactions['hydrogen_bonds'])}")
    print(f"   - Hydrophobic contacts: {len(interactions['hydrophobic'])}")
    
    print(f"\n📋 Binding Site Residues:")
    for residue in sorted(interacting_residues):
        print(f"   - {residue}")
    
    return interactions

# Example usage:
# First convert PDBQT to PDB
subprocess.run("obabel metformin_docked.pdbqt -O metformin_docked.pdb", 
               shell=True, capture_output=True)

interactions = analyze_interactions(
    'protein_clean.pdb',
    'metformin_docked.pdb',
    distance_cutoff=4.0
)
