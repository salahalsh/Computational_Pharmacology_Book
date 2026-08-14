# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.4 Defining the Binding Site
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def calculate_residues_center(pdb_file, chain, residue_numbers):
    """
    Calculate center of specific residues (e.g., catalytic site)
    
    Parameters:
    -----------
    pdb_file : str
        PDB filename
    chain : str
        Chain ID
    residue_numbers : list
        List of residue numbers defining binding site
        
    Returns:
    --------
    tuple : (center_x, center_y, center_z)
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', pdb_file)
    
    atoms = []
    for model in structure:
        for chain_obj in model:
            if chain_obj.id == chain:
                for residue in chain_obj:
                    if residue.id[1] in residue_numbers:
                        atoms.extend(residue.get_atoms())
    
    if not atoms:
        print("❌ Error: Residues not found")
        return None
    
    coords = [atom.get_coord() for atom in atoms]
    center = [sum(c)/len(coords) for c in zip(*coords)]
    
    print(f"✅ Binding site center (from residues):")
    print(f"   - Residues: {residue_numbers}")
    print(f"   - Center: X={center[0]:.2f}, Y={center[1]:.2f}, Z={center[2]:.2f}")
    
    return center

# Example: AMPK catalytic residues (from literature)
# Catalytic site: K45, E51, D88, K168, D184
catalytic_residues = [45, 51, 88, 168, 184]
center = calculate_residues_center('protein_clean.pdb', 'A', catalytic_residues)
