# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.4 Defining the Binding Site
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from Bio.PDB import PDBParser

def find_ligand_center(pdb_file, ligand_resname='AMP'):
    """
    Find center of co-crystallized ligand (defines binding site)
    
    Parameters:
    -----------
    pdb_file : str
        PDB file with co-crystallized ligand
    ligand_resname : str
        Residue name of ligand (e.g., 'AMP', 'ATP', 'GDP')
        
    Returns:
    --------
    tuple : (center_x, center_y, center_z)
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', pdb_file)
    
    # Find ligand atoms
    ligand_atoms = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.get_resname() == ligand_resname:
                    ligand_atoms.extend(residue.get_atoms())
    
    if not ligand_atoms:
        print(f"❌ Error: Ligand {ligand_resname} not found")
        return None
    
    # Calculate center of mass
    coords = [atom.get_coord() for atom in ligand_atoms]
    center = [sum(c)/len(coords) for c in zip(*coords)]
    
    print(f"✅ Binding site center found:")
    print(f"   - Ligand: {ligand_resname}")
    print(f"   - Center: X={center[0]:.2f}, Y={center[1]:.2f}, Z={center[2]:.2f}")
    print(f"   - Atoms: {len(ligand_atoms)}")
    
    return center

# Example: Find AMP binding site in AMPK
center = find_ligand_center('4CFE.pdb', ligand_resname='AMP')
# Output: Center: X=10.5, Y=22.3, Z=15.8
